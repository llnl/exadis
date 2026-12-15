"""
Composable package architecture for the OpenDiS driver.

Instead of subclassing SimulateNetwork once per package (which forces a new
driver class for every combination of packages), each package is a small
object implementing only the hooks it needs. A single driver holds a list of
packages and runs them at well-defined points of the time step.

    precipitates = Precipitates(...)
    fem          = FEM(...)
    sim = SimulateNetworkPackages(..., packages=[fem, precipitates])

Every step stage of the driver (step_begin, step_integrate, ...,
step_update_response, ...) is executed as:

    before_<stage>   of every package that defines it (list order)
    <stage>          of the ONE package that replaces it, or the default
    after_<stage>    of every package that defines it (list order)

A package that needs to fully override a stage (i.e. the base implementation
must not run) declares it in `replaces` and implements the method with the
stage name. At most one package may replace a given stage; otherwise the
driver raises an error at setup, since two full overrides cannot be combined
automatically.

Packages that need specific modules (e.g. FEM needs a MobilityLawFEM, or a
package needs a GLOBAL_MODEL force with a given contribution in its
force_list) declare them in `requires_modules`, either as a type or as a
ModuleRequirement object that inspects the module. The user builds the modules explicitly,
in the usual order, and passes them to the driver as usual. When the run
starts, just before the package initialize() hooks, the driver checks that
the driver modules have the required types, and that the modules bound to
them (TimeIntegration, Topology, ...) use these same objects.

Example packages and a runnable simulation script are in tutorial/example.py.
"""
import sys, time

# Import pyexadis
pyexadis_path = '../python/'
if not pyexadis_path in sys.path: sys.path.append(pyexadis_path)
try:
    from pyexadis_base import DisNetManager, SimulateNetwork
    from pyexadis_base import CalForce, MobilityLaw, TimeIntegration
except ImportError:
    raise ImportError('Cannot import pyexadis')


# Step stages of SimulateNetwork.step(), in execution order
STAGES = (
    'step_begin',
    'step_integrate',
    'step_post_integrate',
    'step_topological_operations',
    'step_update_response',
    'step_write_files',
    'step_print_info',
    'step_visualize',
    'step_end',
)

# Run-level hooks (not replaceable)
RUN_HOOKS = ('initialize', 'finalize', 'write_config')

# Module slots of SimulateNetwork, and the force/mobility modules each
# of them is bound to at construction
MODULE_DEPENDENCIES = {
    'calforce':   (),
    'mobility':   (),
    'timeint':    ('calforce', 'mobility'),
    'topology':   ('calforce', 'mobility'),
    'cross_slip': ('calforce',),
    'collision':  (),
    'remesh':     (),
}
# Attribute holding the python wrapper of a bound force/mobility module
PYTHON_WRAPPER_ATTR = {'calforce': ('force_python', 'force'),
                       'mobility': ('mobility_python', 'mobility')}


def module_uses(module, slot, obj):
    """module_uses: check whether a module (e.g. a TimeIntegration) is bound
    to the force/mobility object obj. Returns True/False, or None when this
    cannot be determined (both are pyexadis modules: the binding is only
    held on the C++ side)."""
    if isinstance(module, TimeIntegration) and module.integrator_type == 'EulerForward':
        return None  # not bound to force/mobility modules
    attr, field = PYTHON_WRAPPER_ATTR[slot]
    if not hasattr(module, attr):
        return None
    wrapper = getattr(module, attr)
    if wrapper is not None:
        return getattr(wrapper, field) is obj
    # module is bound to a pyexadis (C++) module
    native = CalForce if slot == 'calforce' else MobilityLaw
    return None if isinstance(obj, native) else False


# ---------------------------------------------------------------------------
# Module requirements
# ---------------------------------------------------------------------------

class ModuleRequirement:
    """ModuleRequirement: requirement of a package on a driver module.
    check(module) returns the list of problems found (empty if satisfied)."""
    def check(self, module) -> list:
        raise NotImplementedError

    def __repr__(self):
        return type(self).__name__


class IsInstance(ModuleRequirement):
    """IsInstance: the module must be an instance of the given class(es).
    A class given directly in requires_modules is a shorthand for this."""
    def __init__(self, cls):
        self.cls = cls

    def check(self, module):
        if isinstance(module, self.cls):
            return []
        names = (' or '.join(c.__name__ for c in self.cls)
                 if isinstance(self.cls, tuple) else self.cls.__name__)
        return [f'expected a {names}, got {type(module).__name__}']


class AllOf(ModuleRequirement):
    """AllOf: the module must satisfy all the given requirements"""
    def __init__(self, *requirements):
        self.requirements = [as_requirement(r) for r in requirements]

    def check(self, module):
        return [p for r in self.requirements for p in r.check(module)]


class CalForceRequirement(ModuleRequirement):
    """CalForceRequirement: the force module must be a pyexadis CalForce,
    optionally with a given force_mode, and for GLOBAL_MODEL with given
    contributions in its force_list. Each force_list entry is either a
    contribution name, or a tuple of equivalent names of which one must be
    present (e.g. ('FORCE_FFT', 'FORCE_LONG_FFT_SHORT_ISO')).

    Example:
        requires_modules = {
            'calforce': CalForceRequirement(force_mode='GLOBAL_MODEL',
                                            force_list=['FORCE_CORE_SELF_PKEXT'])
        }
    """
    def __init__(self, force_mode=None, force_list=()):
        self.force_mode = force_mode
        self.force_list = [(e,) if isinstance(e, str) else tuple(e) for e in force_list]
        if self.force_list and force_mode not in (None, 'GLOBAL_MODEL'):
            raise ValueError('force_list requirements only apply to GLOBAL_MODEL')

    def check(self, module):
        if not isinstance(module, CalForce):
            return [f'expected a pyexadis CalForce, got {type(module).__name__}']
        problems = []
        if self.force_mode is not None and module.force_mode != self.force_mode:
            problems.append(f'expected force_mode {self.force_mode}, got {module.force_mode}')
        if self.force_list:
            if module.force_mode != 'GLOBAL_MODEL':
                problems.append(f'force_list entries {self.force_list} require GLOBAL_MODEL, '
                                f'got {module.force_mode}')
            elif getattr(module, 'force_list', None) is None:
                # Older pyexadis versions of CalForce do not keep their
                # force_list, in which case the requirement cannot be verified
                problems.append('cannot verify force_list: the CalForce object does not '
                                'store it (update pyexadis)')
            else:
                for names in self.force_list:
                    if not any(n in module.force_list for n in names):
                        problems.append(f'force_list must contain {" or ".join(names)}, '
                                        f'got {sorted(module.force_list)}')
        return problems


def as_requirement(req):
    """as_requirement: convert a requires_modules value into a ModuleRequirement"""
    if isinstance(req, ModuleRequirement):
        return req
    if isinstance(req, type) or (isinstance(req, tuple) and all(isinstance(c, type) for c in req)):
        return IsInstance(req)
    raise TypeError(f'Invalid module requirement {req!r}: expected a class or a ModuleRequirement')


# ---------------------------------------------------------------------------
# Package interface
# ---------------------------------------------------------------------------

class Package:
    """Package: base class for user-defined driver packages

    A package defines any subset of the following methods, all with
    signature (self, sim, N, state):

        before_<stage>, after_<stage>
            additive hooks around a step stage, for any stage in STAGES
        <stage>
            full replacement of a step stage; the stage must also be listed
            in `replaces`. Inside it, sim.default_stage(stage, N, state)
            can be called to run the base implementation if needed.
        initialize, finalize
            run-level hooks, called once before the first step and once
            after the last step (finalize in reverse package order)
        write_config(self, sim, N, state, basename)
            called each time the driver writes a configuration file

    Methods that are not defined are never called.

    Modules: a package that needs specific modules declares them in
    `requires_modules`, mapping a module slot to a class (type check) or a
    ModuleRequirement (e.g. CalForceRequirement). Requirements that depend
    on package options can be set per instance in __init__
    (self.requires_modules = {...}). The driver checks them when the run starts, before
    the initialize() hooks. In its hooks, the package accesses the modules
    through the driver (e.g. sim.mobility).
    """
    # Unique name used to look the package up (sim.get_package(name))
    # and as the default key for package data in the state dict.
    name = None
    # Step stages this package fully replaces
    replaces = ()
    # Names of other packages this package needs (checked at setup)
    requires = ()
    # Names of packages this package cannot run with (checked at setup)
    conflicts = ()
    # Modules this package needs: {slot: class or ModuleRequirement}, e.g.
    # {'mobility': MobilityLawFEM} (checked when the run starts, before the
    # initialize() hooks)
    requires_modules = {}

    def setup(self, sim, state):
        """setup: called when the package is attached to the driver.
        Use it to check options, allocate data, or reference other packages."""
        pass


# ---------------------------------------------------------------------------
# Driver that orchestrates packages
# ---------------------------------------------------------------------------

class SimulateNetworkPackages(SimulateNetwork):
    """SimulateNetworkPackages
    Simulation driver that runs a list of packages at predefined hook points.
    Packages are called in the order they are given (finalize: reverse order).
    """
    def __init__(self, state: dict, *args, packages=None, **kwargs) -> None:
        if packages is None:
            packages = []
        elif isinstance(packages, Package):
            packages = [packages]
        self.packages = list(packages)
        self._check_packages()
        super().__init__(state, *args, **kwargs)
        for pkg in self.packages:
            pkg.setup(self, state)
        self._build_hook_tables()

    def _check_modules(self):
        """Check that the driver modules satisfy the requirements of the
        packages, and that the modules bound to them at construction
        (e.g. TimeIntegration, Topology) use these same objects"""
        for pkg in self.packages:
            for slot, req in pkg.requires_modules.items():
                if slot not in MODULE_DEPENDENCIES:
                    raise ValueError(f'Package {pkg.name} requires unknown module {slot}')
                obj = getattr(self, slot)
                problems = as_requirement(req).check(obj)
                if problems:
                    raise TypeError(f'Package {pkg.name}: module {slot} does not satisfy '
                                    f'the package requirements: ' + '; '.join(problems))
                for dep, bound in MODULE_DEPENDENCIES.items():
                    module = getattr(self, dep)
                    if slot in bound and module is not None and module_uses(module, slot, obj) is False:
                        raise ValueError(f'Package {pkg.name}: module {dep} is not bound to the '
                                         f'{slot} module of the driver. Build {dep} with the '
                                         f'same {type(obj).__name__} object.')

    def _check_packages(self):
        for pkg in self.packages:
            if not isinstance(pkg, Package):
                raise TypeError(f'{pkg} is not a Package instance')
            if pkg.name is None:
                raise ValueError(f'Package {type(pkg).__name__} must define a name')
        names = [pkg.name for pkg in self.packages]
        dup = {n for n in names if names.count(n) > 1}
        if dup:
            raise ValueError(f'Duplicate packages: {sorted(dup)}')
        for pkg in self.packages:
            missing = [r for r in pkg.requires if r not in names]
            if missing:
                raise ValueError(f'Package {pkg.name} requires {missing}')
            clash = [c for c in pkg.conflicts if c in names]
            if clash:
                raise ValueError(f'Package {pkg.name} conflicts with {clash}')

    def _build_hook_tables(self):
        """Pre-compute which packages implement which hook, so that unused
        hooks cost nothing during the time-step loop, and resolve stage
        ownership (replacement) once and for all."""
        self._owner = {}
        for pkg in self.packages:
            for stage in pkg.replaces:
                if stage not in STAGES:
                    raise ValueError(f'Package {pkg.name} replaces unknown stage {stage}')
                if not callable(getattr(pkg, stage, None)):
                    raise ValueError(f'Package {pkg.name} replaces {stage} but does not implement it')
                if stage in self._owner:
                    raise ValueError(f'Stage {stage} is replaced by both packages '
                                     f'{self._owner[stage].name} and {pkg.name}')
                self._owner[stage] = pkg
            for stage in STAGES:
                if stage not in pkg.replaces and callable(getattr(pkg, stage, None)):
                    raise ValueError(f'Package {pkg.name} implements {stage} without '
                                     f'declaring it in `replaces` (use before_/after_{stage} '
                                     f'for additive behavior)')

        def implementers(hook):
            return [pkg for pkg in self.packages if callable(getattr(pkg, hook, None))]

        self._before = {stage: implementers('before_'+stage) for stage in STAGES}
        self._after = {stage: implementers('after_'+stage) for stage in STAGES}
        self._run_hooks = {hook: implementers(hook) for hook in RUN_HOOKS}

    def get_package(self, name):
        """get_package: return the package with the given name, or None"""
        for pkg in self.packages:
            if pkg.name == name:
                return pkg
        return None

    def default_stage(self, stage, N: DisNetManager, state: dict):
        """default_stage: run the base driver implementation of a stage.
        Can be used by a replacing package to reuse the default behavior."""
        return getattr(SimulateNetwork, stage)(self, N, state)

    def _run_stage(self, stage, N: DisNetManager, state: dict):
        for pkg in self._before[stage]:
            getattr(pkg, 'before_'+stage)(self, N, state)
        owner = self._owner.get(stage)
        if owner is not None:
            getattr(owner, stage)(self, N, state)
        else:
            self.default_stage(stage, N, state)
        for pkg in self._after[stage]:
            getattr(pkg, 'after_'+stage)(self, N, state)
        return state

    def step(self, N: DisNetManager, state: dict):
        """step: take a time step of DD simulation on DisNetManager N.
        Each stage runs the before_<stage> package hooks, then the package
        replacing the stage or the default SimulateNetwork implementation,
        then the after_<stage> package hooks (see _run_stage).
        The stages must be listed in the same order as in STAGES."""
        # Step begin
        self._run_stage('step_begin', N, state)

        # Step time-integrate
        self._run_stage('step_integrate', N, state)

        # Step post-integrate
        self._run_stage('step_post_integrate', N, state)

        # Step topological operations
        self._run_stage('step_topological_operations', N, state)

        # Step update response
        self._run_stage('step_update_response', N, state)

        # Step output and visualization
        self._run_stage('step_write_files', N, state)
        self._run_stage('step_print_info', N, state)
        self._run_stage('step_visualize', N, state)

        # Step end
        self._run_stage('step_end', N, state)

    def write_config(self, N: DisNetManager, state: dict, basename=None):
        super().write_config(N, state, basename)
        if basename is None:
            basename = f"config.{state['istep']}"
        for pkg in self._run_hooks['write_config']:
            pkg.write_config(self, N, state, basename)

    def run(self, N: DisNetManager, state: dict):
        """run: run the simulation. Overall sequence:
            - setup (restart check, timer, initial plot)
            - package initialize hooks
            - initial configuration output
            - time-stepping loop: self.step() runs all step stages
            - final results output and plot
            - package finalize hooks (reverse order)
        """
        # Setup
        if self.restart is not None:
            raise TypeError('Restart option only supported with SimulateNetworkPerf driver')

        if not isinstance(self.timeint, TimeIntegration):
            self.exadis_plastic_strain = False

        self.t0 = time.perf_counter()

        if not "istep" in state:
            state["istep"] = 0
        self.tstep = state["istep"]
        self.stop_step = self.tstep + self.num_steps if self.num_steps is not None else self.max_step

        # Packages initialization
        self._check_modules()
        for pkg in self._run_hooks['initialize']:
            pkg.initialize(self, N, state)

        # Initial output and visualization
        if self.vis != None and self.plot_freq != None:
            self.vis.plot_disnet(N, state=state, trim=True, block=False)

        if self.write_freq != None:
            self.write_config(N, state)

        # Time stepping
        while self.iterate(N, state):
            state["istep"] = self.tstep
            self.step(N, state)

        # Final output and visualization
        if self.print_freq != None:
            self.write_results()

        if self.vis != None:
            self.vis.plot_disnet(N, trim=True, block=False)

        # Packages finalization
        for pkg in reversed(self._run_hooks['finalize']):
            pkg.finalize(self, N, state)

        t1 = time.perf_counter()
        print('RUN TIME: %f sec' % (t1-self.t0))

        return state
