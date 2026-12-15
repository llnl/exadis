/*---------------------------------------------------------------------------
 *
 *	ExaDiS python binding module
 *
 *	Nicolas Bertin
 *	bertin1@llnl.gov
 *
 *-------------------------------------------------------------------------*/

#include "exadis_pybind.h"
#include <algorithm>

namespace ExaDiS {

/*---------------------------------------------------------------------------
 *
 *    DisNet binding functions
 *
 *-------------------------------------------------------------------------*/
void SerialDisNet::set_nodes_array(std::vector<std::vector<double> >& nodes_array) {
    nodes.clear();
    for (size_t i = 0; i < nodes_array.size(); i++) {
        if (nodes_array[i].size() == 3)
            add_node(Vec3(&nodes_array[i][0]));
        else if (nodes_array[i].size() == 4)
            add_node(Vec3(&nodes_array[i][0]), (int)nodes_array[i][3]);
        else if (nodes_array[i].size() == 5)
            add_node(NodeTag((int)nodes_array[i][0], (int)nodes_array[i][1]), Vec3(&nodes_array[i][2]));
        else if (nodes_array[i].size() == 6)
            add_node(NodeTag((int)nodes_array[i][0], (int)nodes_array[i][1]), Vec3(&nodes_array[i][2]), (int)nodes_array[i][5]);
        else
            ExaDiS_fatal("Error: node must have 3 (x,y,z), 4 (x,y,z,constraint),\n"
            " 5 (dom,id,x,y,z) or 6 (dom,id,x,y,z,constraint) attributes\n");
    }
    update_ptr();
}

void SerialDisNet::set_segs_array(std::vector<std::vector<double> >& segs_array) {
    segs.clear();
    for (size_t i = 0; i < segs_array.size(); i++) {
        if (segs_array[i].size() == 5)
            add_seg((int)segs_array[i][0], (int)segs_array[i][1], Vec3(&segs_array[i][2]));
        else if (segs_array[i].size() == 8)
            add_seg((int)segs_array[i][0], (int)segs_array[i][1], Vec3(&segs_array[i][2]), Vec3(&segs_array[i][5]));
        else
            ExaDiS_fatal("Error: segment must have 5 (n1,n2,burg) or 8 (n1,n2,burg,plane) attributes\n");
    }
    update_ptr();
}

std::vector<std::vector<double> > SerialDisNet::get_nodes_array() {
    std::vector<std::vector<double> > nodes_array(number_of_nodes());
    for (int i = 0; i < number_of_nodes(); i++) {
        std::vector<double> node = {
            (double)nodes[i].tag.domain, (double)nodes[i].tag.index,
            nodes[i].pos[0], nodes[i].pos[1], nodes[i].pos[2],
            (double)nodes[i].constraint
        };
        nodes_array[i] = node;
    }
    return nodes_array;
}

std::vector<std::vector<double> > SerialDisNet::get_segs_array() {
    std::vector<std::vector<double> > segs_array(number_of_segs());
    for (int i = 0; i < number_of_segs(); i++) {
        std::vector<double> seg = {
            (double)segs[i].n1, (double)segs[i].n2,
            segs[i].burg[0], segs[i].burg[1], segs[i].burg[2],
            segs[i].plane[0], segs[i].plane[1], segs[i].plane[2]
        };
        segs_array[i] = seg;
    }
    return segs_array;
}

bool SerialDisNet::sanity_check() {
    bool is_sane = true;
    int Nnodes = number_of_nodes();
    for (int i = 0; i < number_of_segs(); i++) {
        if (segs[i].n1 < 0 || segs[i].n1 >= Nnodes ||
            segs[i].n2 < 0 || segs[i].n2 >= Nnodes)
            ExaDiS_fatal("Error: invalid segment connectivity found in network\n");
    }
#if 1
    // Check Burgers vector conservation
    generate_connectivity();
    int nb = 0; int nc = 0; int nl = 0; int nd = 0;
    for (int i = 0; i < number_of_nodes(); i++) {
        if (conn[i].num == 0) nc++;
        Vec3 bsum(0.0);
        for (int j = 0; j < conn[i].num; j++) {
            Vec3 b = segs[conn[i].seg[j]].burg;
            bsum += conn[i].order[j]*b;
            if (b.norm2() < 1e-5) nl++;
        }
        double b2 = bsum.norm2();
        if (b2 > 1e-5) {
            nb++;
            //printf("Warning: Burgers vector is not conserved for node %d (bsum = %e, conn = %lu)\n",
            //i, sqrt(b2), conn[i].num);
            if (conn[i].num > 1) nd++;
        }
    }

    if (nb == 0) {
        //ExaDiS_log("Burgers vector is conserved for all nodes\n");
    } else {
        ExaDiS_log("Warning: Burgers vector is not conserved for %d node(s)\n", nb);
        if (nd > 0) ExaDiS_log(" Warning: Burgers vector is not conserved for %d node(s) with more than 1 arm\n", nd);
    }
#if 1
    if (nc > 0) ExaDiS_log("Warning: %d node(s) are unconnected\n", nc);
    if (nl > 0) ExaDiS_log("Warning: %d link(s) have zero Burgers vector\n", nl);
#endif
    is_sane = (nb == 0);
#endif
    return is_sane;
}

void Cell::set_pbc(std::vector<int> pbc) {
    if (pbc.size() == 1) {
        xpbc = ypbc = zpbc = pbc[0];
    } else if (pbc.size() == 3) {
        xpbc = pbc[0]; ypbc = pbc[1]; zpbc = pbc[2];
    } else {
        ExaDiS_fatal("Error: input must be an array of size 1 or 3 in set_pbc()\n");
    }
}

std::vector<int> Cell::get_pbc() {
    std::vector<int> pbc = {xpbc, ypbc, zpbc};
    return pbc;
}

std::vector<Vec3> Cell::pbc_position_array(std::vector<Vec3>& r0, std::vector<Vec3>& r) {
    if (r0.size() != r.size())
        ExaDiS_fatal("Error: reference and target position arrays must have the same size for closest_image()\n");
    std::vector<Vec3> rpbc = r;
    for (size_t i = 0; i < r.size(); i++)
        rpbc[i] = pbc_position(r0[i], r[i]);
    return rpbc;
}

std::vector<Vec3> Cell::pbc_position_array(Vec3& r0, std::vector<Vec3>& r) {
    std::vector<Vec3> rpbc = r;
    for (size_t i = 0; i < r.size(); i++)
        rpbc[i] = pbc_position(r0, r[i]);
    return rpbc;
}

std::vector<Vec3> Cell::pbc_fold_array(std::vector<Vec3>& r) {
    std::vector<Vec3> rpbc = r;
    for (size_t i = 0; i < r.size(); i++)
        rpbc[i] = pbc_fold(r[i]);
    return rpbc;
}

std::vector<bool> Cell::is_inside_array(std::vector<Vec3>& r) {
    std::vector<bool> inside(r.size());
    for (size_t i = 0; i < r.size(); i++)
        inside[i] = is_inside(r[i]);
    return inside;
}

/*---------------------------------------------------------------------------
 *
 *    Parameters / Crystal binding
 *
 *-------------------------------------------------------------------------*/
Params::Params(
    std::string crystalname,
    double _burgmag,
    double _MU, double _NU, double _a,
    double _maxseg, double _minseg,
    double _rann, double _rtol,
    double _maxdt, double _nextdt,
    int _split3node)
{
    set_default_params();
    crystal.set_crystal_type(crystalname);
    burgmag = _burgmag;
    MU = _MU;
    NU = _NU;
    a = _a;
    maxseg = _maxseg;
    minseg = _minseg;
    rann = _rann;
    rtol = _rtol;
    maxdt = _maxdt;
    nextdt = _nextdt;
    split3node = _split3node;
}

void CrystalParams::set_crystal_type(std::string crystalname) {
    if (!crystalname.empty()) {
        if (crystalname == "bcc" || crystalname == "BCC") type = BCC_CRYSTAL;
        else if (crystalname == "fcc" || crystalname == "FCC") type = FCC_CRYSTAL;
        else ExaDiS_fatal("Error: unknown crystal type %s in the python binding\n", crystalname.c_str());
    }
}

namespace pybind {

/*---------------------------------------------------------------------------
 *
 *    Utility functions
 *
 *-------------------------------------------------------------------------*/
void initialize(int num_threads, int device_id, bool verbose) {
    Kokkos::InitializationSettings args;
    if (num_threads > 0) args.set_num_threads(num_threads);
    args.set_device_id(device_id);
    Kokkos::initialize(args);
    if (verbose)
        Kokkos::DefaultExecutionSpace{}.print_configuration(std::cout);
}

void finalize() {
    Kokkos::finalize();
}

std::vector<int> map_node_tags(DeviceDisNet* net, std::vector<NodeTag>& tags) {
    std::vector<int> tagmap(net->Nnodes_local);
    
    // If no tags are provided, return the identity mapping
    if (tags.size() == 0) {
        for (int i = 0; i < net->Nnodes_local; i++)
            tagmap[i] = i;
        return tagmap;
    }
    
    if (tags.size() != net->Nnodes_local)
        ExaDiS_fatal("Error: tags list must have the same size as the number of nodes\n");
    
    std::map<NodeTag, int> map;
    #if EXADIS_FULL_UNIFIED_MEMORY
        for (int i = 0; i < net->Nnodes_local; i++)
            map.emplace(net->nodes(i).tag, i);
    #else
        T_nodes::HostMirror h_nodes = Kokkos::create_mirror_view(net->nodes);
        Kokkos::deep_copy(h_nodes, net->nodes);
        for (int i = 0; i < net->Nnodes_local; i++)
            map.emplace(h_nodes(i).tag, i);
    #endif
    
    for (size_t i = 0; i < tags.size(); i++) {
        auto iter = map.find(tags[i]);
        if (iter == map.end())
            ExaDiS_fatal("Error: cannot find node tag (%d,%d)\n", tags[i].domain, tags[i].index);
        tagmap[i] = iter->second;
    }
    
    return tagmap;
}

void set_positions(System* system, std::vector<Vec3>& pos) {
    auto net = system->get_device_network();
    
    if (pos.size() != net->Nnodes_local)
        ExaDiS_fatal("Error: positions list must have the same size as the number of nodes\n");
    
    #if EXADIS_FULL_UNIFIED_MEMORY
        for (int i = 0; i < net->Nnodes_local; i++)
            net->nodes(i).pos = pos[i];
    #else
        T_nodes::HostMirror h_nodes = Kokkos::create_mirror_view(net->nodes);
        Kokkos::deep_copy(h_nodes, net->nodes);
        for (int i = 0; i < net->Nnodes_local; i++)
            h_nodes(i).pos = pos[i];
        Kokkos::deep_copy(net->nodes, h_nodes);
    #endif
}

void set_forces(System* system, std::vector<Vec3>& forces, std::vector<NodeTag>& tags) {
    auto net = system->get_device_network();
    
    if (forces.size() != net->Nnodes_local)
        ExaDiS_fatal("Error: forces list must have the same size as the number of nodes\n");
    
    // Map forces to nodes using tags if needed
    std::vector<int> tagmap = map_node_tags(net, tags);
    
    #if EXADIS_FULL_UNIFIED_MEMORY
        for (int i = 0; i < net->Nnodes_local; i++)
            net->nodes(tagmap[i]).f = forces[i];
    #else
        T_nodes::HostMirror h_nodes = Kokkos::create_mirror_view(net->nodes);
        Kokkos::deep_copy(h_nodes, net->nodes);
        for (int i = 0; i < net->Nnodes_local; i++)
            h_nodes(tagmap[i]).f = forces[i];
        Kokkos::deep_copy(net->nodes, h_nodes);
    #endif
}

void set_velocities(System* system, std::vector<Vec3>& vels, std::vector<NodeTag>& tags) {
    auto net = system->get_device_network();
    
    if (vels.size() != net->Nnodes_local)
        ExaDiS_fatal("Error: velocities list must have the same size as the number of nodes\n");
    
    // Map velocities to nodes using tags if needed
    std::vector<int> tagmap = map_node_tags(net, tags);
    
    #if EXADIS_FULL_UNIFIED_MEMORY
        for (int i = 0; i < net->Nnodes_local; i++)
            net->nodes(tagmap[i]).v = vels[i];
    #else
        T_nodes::HostMirror h_nodes = Kokkos::create_mirror_view(net->nodes);
        Kokkos::deep_copy(h_nodes, net->nodes);
        for (int i = 0; i < net->Nnodes_local; i++)
            h_nodes(tagmap[i]).v = vels[i];
        Kokkos::deep_copy(net->nodes, h_nodes);
    #endif
}

std::vector<Vec3> get_forces(System* system) {
    std::vector<Vec3> forces;
    
    auto net = system->get_device_network();
    #if EXADIS_FULL_UNIFIED_MEMORY
        for (int i = 0; i < net->Nnodes_local; i++)
            forces.emplace_back(net->nodes(i).f);
    #else
        T_nodes::HostMirror h_nodes = Kokkos::create_mirror_view(net->nodes);
        Kokkos::deep_copy(h_nodes, net->nodes);
        for (int i = 0; i < net->Nnodes_local; i++)
            forces.emplace_back(h_nodes(i).f);
    #endif

    return forces;
}

std::vector<Vec3> get_velocities(System* system) {
    std::vector<Vec3> vels;
    
    auto net = system->get_device_network();
    #if EXADIS_FULL_UNIFIED_MEMORY
        for (int i = 0; i < net->Nnodes_local; i++)
            vels.emplace_back(net->nodes(i).v);
    #else
        T_nodes::HostMirror h_nodes = Kokkos::create_mirror_view(net->nodes);
        Kokkos::deep_copy(h_nodes, net->nodes);
        for (int i = 0; i < net->Nnodes_local; i++)
            vels.emplace_back(h_nodes(i).v);
    #endif

    return vels;
}

std::vector<Vec3> get_positions(System* system) {
    std::vector<Vec3> pos;
    
    auto net = system->get_device_network();
    #if EXADIS_FULL_UNIFIED_MEMORY
        for (int i = 0; i < net->Nnodes_local; i++)
            pos.emplace_back(net->nodes(i).pos);
    #else
        T_nodes::HostMirror h_nodes = Kokkos::create_mirror_view(net->nodes);
        Kokkos::deep_copy(h_nodes, net->nodes);
        for (int i = 0; i < net->Nnodes_local; i++)
            pos.emplace_back(h_nodes(i).pos);
    #endif

    return pos;
}


/*---------------------------------------------------------------------------
 *
 *    ExaDisNet binding
 *    Wrap the dislocation network into an ExaDiS system object.
 *    This allows to save on overhead time when driving a GPU simulation
 *    and prevents unnecessary memory copies between spaces.
 *
 *-------------------------------------------------------------------------*/
ExaDisNet generate_prismatic_config_system(Crystal crystal, double Lbox, int numsources,
                                           double radius, double maxseg=-1, int seed=1234, bool uniform=0)
{
    SerialDisNet* config = generate_prismatic_config(crystal, Lbox, numsources, radius, maxseg, seed, uniform);
    System* system = make_system(config, Crystal(crystal), Params());
    return ExaDisNet(system);
}

ExaDisNet generate_prismatic_config_system(Crystal crystal, Cell cell, int numsources,
                                           double radius, double maxseg=-1, int seed=1234, bool uniform=0)
{
    SerialDisNet* config = generate_prismatic_config(crystal, cell, numsources, radius, maxseg, seed, uniform);
    System* system = make_system(config, Crystal(crystal), Params());
    return ExaDisNet(system);
}

ExaDisNet read_paradis_system(const char* file, bool verbose)
{
    SerialDisNet* config = read_paradis(file, verbose);
    System* system = make_system(config, Crystal(), Params());
    return ExaDisNet(system);
}

/*---------------------------------------------------------------------------
 *
 *    Force binding
 *
 *-------------------------------------------------------------------------*/
template<class F>
ForceBind make_force(Params& params, typename F::Params& fparams, Cell cell)
{
    params.check_params(false);
    System* system = make_system(new SerialDisNet(cell), Crystal(params.crystal), params);
    
    Force* force = exadis_new<F>(system, fparams);
    
    int model = -1;
    if (std::is_same<F, ForceType::LINE_TENSION_MODEL>::value)
        model = ForceBind::LINE_TENSION_MODEL;
    else if (std::is_same<F, ForceType::CUTOFF_MODEL>::value)
        model = ForceBind::CUTOFF_MODEL;
    else if (std::is_same<F, ForceType::DDD_FFT_MODEL>::value)
        model = ForceBind::DDD_FFT_MODEL;
    else if (std::is_same<F, ForceType::SUBCYCLING_MODEL>::value)
        model = ForceBind::SUBCYCLING_MODEL;
    else if (std::is_same<F, ForceFFT>::value)
        model = ForceBind::FORCE_FFT;
    else
        ExaDiS_fatal("Error: invalid force type requested in the python binding\n");
    
    double cutoff = system->neighbor_cutoff; // needed in topology force calculations
    
    exadis_delete(system);
    
    return ForceBind(force, model, params, cutoff);
}

/*---------------------------------------------------------------------------
 *
 *    Function:     cast_force_params
 *                  Convert the parameters of a GLOBAL_MODEL force contribution
 *                  given either as a Params object, or as a dict of keyword
 *                  arguments of the python Params class.
 *
 *-------------------------------------------------------------------------*/
template<class P>
P cast_force_params(const std::string& key, py::handle value)
{
    if (py::isinstance<py::dict>(value)) {
        py::handle cls = py::detail::get_type_handle(typeid(P), false);
        if (!cls)
            throw py::type_error("No python binding found for the Params class of force "
                                 "contribution " + key + ": give a Params object instead of a dict");
        return cls(**py::reinterpret_borrow<py::dict>(value)).template cast<P>();
    }
    return value.cast<P>();
}

std::vector<std::string> global_force_list()
{
    std::vector<std::string> forces;
    #define X(TYPE, ALIAS) forces.push_back(#ALIAS);
        EXADIS_FORCE_GLOBAL_LIST
    #undef X
    // composite force
    forces.push_back("FORCE_LONG_FFT_SHORT_ISO");
    // full models
    forces.push_back("LINE_TENSION_MODEL");
    forces.push_back("CUTOFF_MODEL");
    forces.push_back("DDD_FFT_MODEL");
    return forces;
}

ForceBind make_force_global(Params& params, py::dict& fparams, Cell cell)
{
    // Check force keys before building anything
    std::vector<std::string> available = global_force_list();
    for (auto item : fparams) {
        std::string key = item.first.cast<std::string>();
        if (std::find(available.begin(), available.end(), key) == available.end()) {
            std::string msg = "Unknown GLOBAL_MODEL force contribution " + key + ". Available contributions:";
            for (auto& f : available) msg += " " + f;
            msg += ". Contributions defined in packages require ExaDiS to be built "
                   "with the package enabled (cmake option -DEXADIS_PACKAGES=...)";
            throw py::value_error(msg);
        }
    }

    params.check_params(false);
    System* system = make_system(new SerialDisNet(cell), Crystal(params.crystal), params);

    ForceType::GLOBAL_MODEL* force = exadis_new<ForceType::GLOBAL_MODEL>();
    try {
        for (auto item : fparams) {
            std::string key = item.first.cast<std::string>();
            bool matched = false;

            // Auto-generated mapping from string keys to add<T> calls
            #define X(TYPE, ALIAS) \
                if (!matched && key == #ALIAS) { \
                    ForceGlobal::ALIAS::Params p = cast_force_params<ForceGlobal::ALIAS::Params>(key, item.second); \
                    force->add<ForceGlobal::ALIAS>(system, p); \
                    matched = true; \
                }
                EXADIS_FORCE_GLOBAL_LIST
            #undef X

            // Composite builder
            if (!matched && key == "FORCE_LONG_FFT_SHORT_ISO") {
                force->add_LONG_FFT_SHORT_ISO(system,
                    cast_force_params<ForceGlobal::FORCE_FFT::Params>(key, item.second)
                );
                matched = true;
            }
            // Full models
            else if (!matched && key == "LINE_TENSION_MODEL") {
                force->add<ForceGlobal::FORCE_LINE_TENSION>(system,
                    cast_force_params<ForceGlobal::FORCE_LINE_TENSION::Params>(key, item.second)
                );
                matched = true;
            } else if (!matched && key == "CUTOFF_MODEL") {
                force->add<ForceGlobal::FORCE_CORE_SELF_PKEXT>(system, ForceGlobal::FORCE_CORE_SELF_PKEXT::Params());
                force->add<ForceGlobal::FORCE_SEGSEG_ISO>(system,
                    cast_force_params<ForceGlobal::FORCE_SEGSEG_ISO::Params>(key, item.second)
                );
                matched = true;
            } else if (!matched && key == "DDD_FFT_MODEL") {
                force->add<ForceGlobal::FORCE_CORE_SELF_PKEXT>(system, ForceGlobal::FORCE_CORE_SELF_PKEXT::Params());
                force->add_LONG_FFT_SHORT_ISO(system,
                    cast_force_params<ForceGlobal::FORCE_FFT::Params>(key, item.second)
                );
                matched = true;
            }
        }
    } catch (...) {
        exadis_delete(force);
        exadis_delete(system);
        throw;
    }

    double cutoff = system->neighbor_cutoff; // needed in topology force calculations

    exadis_delete(system);

    return ForceBind(force, ForceBind::GLOBAL_MODEL, params, cutoff);
}

std::vector<Vec3> compute_force_n2(ExaDisNet& disnet, double MU, double NU, double a)
{
    Params params;
    params.MU = MU;
    params.NU = NU;
    params.a = a;
    
    System* system = disnet.system;
    system->params = params;
    
    Force* force = new ForceType::BRUTE_FORCE_N2(system);
    force->compute(system);
    std::vector<Vec3> forces = get_forces(system);
    delete force;
    
    return forces;
}

std::vector<Vec3> compute_force_cutoff(ExaDisNet& disnet, double MU, double NU, double a,
                                       double cutoff, double maxseg)
{
    Params params;
    params.MU = MU;
    params.NU = NU;
    params.a = a;
    params.maxseg = maxseg;
    
    System* system = disnet.system;
    system->params = params;
    
    Force* force = new ForceType::FORCE_SEGSEG_ISO(system, cutoff);
    force->pre_compute(system);
    force->compute(system);
    std::vector<Vec3> forces = get_forces(system);
    delete force;
    
    return forces;
}

std::vector<Vec3> compute_force_segseglist(ExaDisNet& disnet, double MU, double NU, double a,
                                           std::vector<std::vector<int> >& segseglist)
{
    Params params;
    params.MU = MU;
    params.NU = NU;
    params.a = a;
    
    System* system = disnet.system;
    system->params = params;
    
    ForceType::FORCE_SEGSEG_ISO* force = new ForceType::FORCE_SEGSEG_ISO(system, 0.0);
    
    SegSegList* ssl = force->get_segseglist();
    ssl->Nsegseg = (int)segseglist.size();
    Kokkos::resize(ssl->segseglist, ssl->Nsegseg);
    for (size_t i = 0; i < segseglist.size(); i++) {
        int s1 = segseglist[i][0];
        int s2 = segseglist[i][1];
        if (s1 < 0 || s1 >= system->Nsegs_total() ||
            s2 < 0 || s2 >= system->Nsegs_total())
            ExaDiS_fatal("Error: invalid segment index in compute_force_segseglist\n");
        ssl->segseglist.h_view(i) = SegSeg(s1, s2);
    }
    Kokkos::deep_copy(ssl->segseglist.d_view, ssl->segseglist.h_view);
    force->compute(system);
    std::vector<Vec3> forces = get_forces(system);
    delete force;
    
    return forces;
}

/*---------------------------------------------------------------------------
 *
 *    Mobility binding
 *
 *-------------------------------------------------------------------------*/
MobilityBind make_mobility_python(Params& params, py::object pymobility)
{
    params.check_params(false);
    Mobility* mobility = exadis_new<MobilityPython>(pymobility);
    return MobilityBind(mobility, params);
}

std::vector<Vec3> compute_mobility(ExaDisNet& disnet, MobilityBind& mobbind,
                                   std::vector<Vec3> forces,
                                   std::vector<NodeTag> tags)
{
    System* system = disnet.adjust_system(mobbind.params);
    
    // Set forces
    set_forces(system, forces, tags);
    
    Mobility* mobility = mobbind.mobility;
    mobility->compute(system);
    std::vector<Vec3> vels = get_velocities(system);
    
    return vels;
}

Vec3 compute_node_mobility(ExaDisNet& disnet, int i, MobilityBind& mobbind, Vec3 fi)
{
    System* system = disnet.adjust_system(mobbind.params);
    
    Mobility* mobility = mobbind.mobility;
    return mobility->node_velocity(system, i, fi);
}

/*---------------------------------------------------------------------------
 *
 *    Integrator binding
 *
 *-------------------------------------------------------------------------*/
template<class I>
IntegratorBind make_integrator(Params& params, typename I::Params itgrparams,
                               ForceBind& forcebind, MobilityBind& mobbind)
{
    params.check_params(false);
    System* system = make_system(new SerialDisNet(), Crystal(params.crystal), params);
    
    Force* force = forcebind.force;
    Mobility* mobility = mobbind.mobility;
    Integrator* integrator = new I(system, force, mobility, itgrparams);
    
    exadis_delete(system);
    
    return IntegratorBind(integrator, params);
}

double integrate(ExaDisNet& disnet, IntegratorBind& itgrbind,
                 std::vector<Vec3> vels, std::vector<double> applied_stress,
                 std::vector<NodeTag> tags)
{
    System* system = disnet.adjust_system(itgrbind.params);
    system->extstress = Mat33().voigt(applied_stress.data());
    
    // Set velocities
    set_velocities(system, vels, tags);
    
    Integrator* integrator = itgrbind.integrator;
    integrator->integrate(system);
    double dt = system->realdt;
    
    // Warning: we also compute plastic strain here
    system->plastic_strain();
    
    // Warning: we also reset/update glide planes here
    system->reset_glide_planes();
    
    return dt;
}

double integrate_euler(ExaDisNet& disnet, Params& _params, double dt, std::vector<Vec3> vels,
                       std::vector<NodeTag> tags)
{
    Params params = _params;
    params.nextdt = dt;
    
    System* system = disnet.system;
    system->params = params;
    
    // Set velocities
    set_velocities(system, vels, tags);
    
    Integrator* integrator = new IntegratorEuler(system);
    integrator->integrate(system);
    delete integrator;
    
    // Warning: we also compute plastic strain here
    system->plastic_strain();
    
    // Warning: we also reset/update glide planes here
    system->reset_glide_planes();
    
    return dt;
}

/*---------------------------------------------------------------------------
 *
 *    Collision binding
 *
 *-------------------------------------------------------------------------*/
CollisionBind make_collision(std::string collision_mode, Params& params)
{
    params.check_params(false);
    System* system = make_system(new SerialDisNet(), Crystal(params.crystal), params);
    
    Collision* collision;
    if (collision_mode == "Retroactive" || collision_mode == "Proximity")
        collision = new CollisionRetroactive(system);
    else if (collision_mode == "None")
        collision = new Collision(system);
    else
        ExaDiS_fatal("Error: invalid collision mode %s\n", collision_mode.c_str());
    
    exadis_delete(system);
    
    return CollisionBind(collision, params);
}

void handle_collision(ExaDisNet& disnet, CollisionBind& collisionbind,
                      std::vector<Vec3> xold, double dt)
{
    System* system = disnet.adjust_system(collisionbind.params);
    // Make sure we have a value set for rann
    if (system->params.rann < 0.0)
        ExaDiS_fatal("Error: undefined value of rann in CollisionRetroactive\n");
    
    // We need to allocate xold positions
    SerialDisNet* net = system->get_serial_network();
    Kokkos::resize(system->xold, net->number_of_nodes());
    T_x::HostMirror h_xold = Kokkos::create_mirror_view(system->xold);
    if (xold.size() == 0) {
        // Use current positions
        for (int i = 0; i < net->number_of_nodes(); i++)
            h_xold(i) = net->nodes[i].pos;
    } else {
        // Use input positions
        if (xold.size() != net->number_of_nodes())
            ExaDiS_fatal("Error: old positions list must have the same size as the number of nodes\n");
        for (int i = 0; i < net->number_of_nodes(); i++)
            h_xold(i) = xold[i];
    }
    Kokkos::deep_copy(system->xold, h_xold);
    
    // TO FIX: we also need last nodal velocities here...
    system->realdt = dt; // used for time interval
    
    Collision* collision = collisionbind.collision;
    collision->handle(system);
}

/*---------------------------------------------------------------------------
 *
 *    Topology binding
 *
 *-------------------------------------------------------------------------*/
TopologyBind make_topology(std::string topology_mode, Params& params,
                           typename Topology::Params topolparams,
                           ForceBind& forcebind, MobilityBind& mobbind)
{
    params.check_params(false);
    System* system = make_system(new SerialDisNet(), Crystal(params.crystal), params);
    
    Force* force = forcebind.force;
    Mobility* mobility = mobbind.mobility;
    double cutoff = forcebind.neighbor_cutoff; // required for topology force calculation
    
    Topology* topology;
    if (topology_mode == "TopologyParallel") {
        if (forcebind.model == ForceBind::LINE_TENSION_MODEL) {
            topology = make_topology_parallel<ForceType::LINE_TENSION_MODEL>(system, force, mobility, topolparams);
        } else if (forcebind.model == ForceBind::CUTOFF_MODEL) {
            topology = make_topology_parallel<ForceType::CUTOFF_MODEL>(system, force, mobility, topolparams);
        } else if (forcebind.model == ForceBind::DDD_FFT_MODEL) {
            topology = make_topology_parallel<ForceType::DDD_FFT_MODEL>(system, force, mobility, topolparams);
        } else if (forcebind.model == ForceBind::SUBCYCLING_MODEL) {
            topology = make_topology_parallel<ForceType::SUBCYCLING_MODEL>(system, force, mobility, topolparams);
        } else if (forcebind.model == ForceBind::GLOBAL_MODEL) {
            topology = make_topology_parallel<ForceType::GLOBAL_MODEL>(system, force, mobility, topolparams);
        } else {
            ExaDiS_fatal("Error: invalid force type for TopologyParallel binding\n");
        }
    } else if (topology_mode == "TopologySerial") {  
        topology = new TopologySerial(system, force, mobility, topolparams);
    } else if (topology_mode == "None") {  
        topology = new Topology(system);
    } else {
        ExaDiS_fatal("Error: invalid topology mode %s\n", topology_mode.c_str());
    }
    
    exadis_delete(system);
    
    return TopologyBind(topology, params, cutoff);
}

void handle_topology(ExaDisNet& disnet, TopologyBind& topolbind, double dt)
{
    System* system = disnet.adjust_system(topolbind.params);
    system->neighbor_cutoff = topolbind.neighbor_cutoff; // required for topology force calculation
    system->realdt = dt; // used for determining the noise level
    
    Topology* topology = topolbind.topology;
    topology->handle(system);
}

/*---------------------------------------------------------------------------
 *
 *    Remesh binding
 *
 *-------------------------------------------------------------------------*/
RemeshBind make_remesh(std::string remesh_rule, Params& params, RemeshSerial::Params& remeshparams)
{
    params.check_params(false);
    System* system = make_system(new SerialDisNet(), Crystal(params.crystal), params);
    
    Remesh* remesh;
    if (remesh_rule == "LengthBased") {
        remesh = new RemeshSerial(system, remeshparams);
    } else if (remesh_rule == "None") { 
        remesh = new Remesh(system);
    } else {
        ExaDiS_fatal("Error: invalid remesh rule %s\n", remesh_rule.c_str());
    }
    
    exadis_delete(system);
    
    return RemeshBind(remesh, params);
}

void remesh(ExaDisNet& disnet, RemeshBind& remeshbind)
{
    System* system = disnet.adjust_system(remeshbind.params);
    
    Remesh* remesh = remeshbind.remesh_class;
    remesh->remesh(system);
}

/*---------------------------------------------------------------------------
 *
 *    Cross-slip binding
 *
 *-------------------------------------------------------------------------*/
CrossSlipBind make_cross_slip(std::string cross_slip_mode, Params& params, ForceBind& forcebind)
{
    System* system = make_system(new SerialDisNet(), Crystal(params.crystal), params);
    
    Force* force = forcebind.force;
    double cutoff = forcebind.neighbor_cutoff; // required for force calculation
    
    CrossSlip* crossslip;
    if (cross_slip_mode == "ForceBasedParallel") {
        if (forcebind.model == ForceBind::LINE_TENSION_MODEL) {
            crossslip = new CrossSlipParallel<ForceType::LINE_TENSION_MODEL>(system, force);
        } else if (forcebind.model == ForceBind::CUTOFF_MODEL) {
            crossslip = new CrossSlipParallel<ForceType::CUTOFF_MODEL>(system, force);
        } else if (forcebind.model == ForceBind::DDD_FFT_MODEL) {
            crossslip = new CrossSlipParallel<ForceType::DDD_FFT_MODEL>(system, force);
        } else if (forcebind.model == ForceBind::SUBCYCLING_MODEL) {
            crossslip = new CrossSlipParallel<ForceType::SUBCYCLING_MODEL>(system, force);
        } else if (forcebind.model == ForceBind::GLOBAL_MODEL) {
            crossslip = new CrossSlipParallel<ForceType::GLOBAL_MODEL>(system, force);
        } else {
            ExaDiS_fatal("Error: invalid force type for CrossSlipParallel binding\n");
        }
    } else if (cross_slip_mode == "ForceBasedSerial") {  
        crossslip = new CrossSlipSerial(system, force);
    } else if (cross_slip_mode == "None") { 
        crossslip = new CrossSlip(system);
    } else {
        ExaDiS_fatal("Error: invalid cross-slip mode %s\n", cross_slip_mode.c_str());
    }
    
    exadis_delete(system);
    
    return CrossSlipBind(crossslip, params, cutoff);
}

void handle_cross_slip(ExaDisNet& disnet, CrossSlipBind& crossslipbind)
{
    System* system = disnet.adjust_system(crossslipbind.params);
    system->neighbor_cutoff = crossslipbind.neighbor_cutoff; // required for force calculation
    
    CrossSlip* crossslip = crossslipbind.crossslip;
    crossslip->handle(system);
}


/*---------------------------------------------------------------------------
 *
 *    Binding module
 *
 *-------------------------------------------------------------------------*/
PYBIND11_MODULE(pyexadis, m) {
    m.doc() = "ExaDiS python module";
    
    m.attr("__version__") = EXADIS_VERSION;
    m.attr("__build__") = "Serial";
    m.attr("MPI") = py::bool_(false);

    // Packages compiled into the module (cmake option EXADIS_PACKAGES)
    std::vector<std::string> packages;
    #define X(NAME) packages.push_back(#NAME);
        EXADIS_PACKAGE_LIST
    #undef X
    m.attr("packages") = packages;

    // Constants
    m.attr("BCC_CRYSTAL") = py::int_((int)BCC_CRYSTAL);
    m.attr("FCC_CRYSTAL") = py::int_((int)FCC_CRYSTAL);
    
    // Classes
    py::class_<Params>(m, "Params")
        .def(py::init<>())
        .def(py::init<std::string, double, double, double, double, double, double, double, double, double, double, int>(),
             py::arg("crystal")="", py::arg("burgmag"), py::arg("mu"), py::arg("nu"), py::arg("a"), 
             py::arg("maxseg"), py::arg("minseg"), py::arg("rann")=-1.0, py::arg("rtol")=-1.0, 
             py::arg("maxdt")=1e-7, py::arg("nextdt")=1e-12, py::arg("split3node")=1)
        .def_readwrite("crystalparams", &Params::crystal, "Crystal parameters")
        .def_readwrite("burgmag", &Params::burgmag, "Burgers vector magnitude (scaling length)")
        .def_readwrite("mu", &Params::MU, "Shear modulus")
        .def_readwrite("nu", &Params::NU, "Poisson's ratio")
        .def_readwrite("a", &Params::a, "Dislocation core radius")
        .def_readwrite("maxseg", &Params::maxseg, "Maximum line discretization length")
        .def_readwrite("minseg", &Params::minseg, "Minimum line discretization length")
        .def_readwrite("rann", &Params::rann, "Annihilation distance")
        .def_readwrite("rtol", &Params::rtol, "Error tolerance")
        .def_readwrite("maxdt", &Params::maxdt, "Maximum timestep size")
        .def_readwrite("nextdt", &Params::nextdt, "Starting timestep size")
        .def_readwrite("split3node", &Params::split3node, "Enable splitting of 3-nodes");
    
    py::class_<CrystalParams>(m, "CrystalParams")
        .def(py::init<>())
        .def("set_crystal_type", &CrystalParams::set_crystal_type, "Set the crystal type")
        .def_readonly("type", &Crystal::type, "Index of the crystal type")
        .def_readwrite("R", &CrystalParams::R, "Crystal orientation matrix")
        .def_readwrite("use_glide_planes", &CrystalParams::use_glide_planes, "Use and maintain dislocation glide planes")
        .def_readwrite("enforce_glide_planes", &CrystalParams::enforce_glide_planes, "Enforce glide planes option")
        .def_readwrite("num_bcc_plane_families", &CrystalParams::num_bcc_plane_families, "Number of BCC plane families (1, 2, or 3)");
    
    py::class_<Crystal, CrystalParams>(m, "Crystal")
        .def(py::init<int>(), py::arg("type"))
        .def(py::init<int, Mat33>(), py::arg("type"), py::arg("R"))
        .def(py::init<const CrystalParams&>(), py::arg("crystalparams"))
        .def("set_orientation", (void (Crystal::*)(Mat33)) &Crystal::set_orientation, "Set crystal orientation matrix")
        .def("set_orientation", (void (Crystal::*)(Vec3)) &Crystal::set_orientation, "Set crystal orientation via Euler angles");
        
    py::class_<Cell>(m, "Cell")
        .def(py::init<>())
        .def(py::init<double, bool>(), py::arg("Lbox"), py::arg("centered")=false)
        .def(py::init<const Vec3&, bool>(), py::arg("Lvecbox"), py::arg("centered")=false)
        .def(py::init<const Vec3&, const Vec3&>(), py::arg("bmin"), py::arg("bmax"))
        .def(py::init<const Mat33&, const Vec3&, std::vector<int> >(), py::arg("h"), py::arg("origin")=Vec3(0.0),
             py::arg("is_periodic")=std::vector<int>({PBC_BOUND,PBC_BOUND,PBC_BOUND}))
        .def(py::init([](Cell& cell) { return new Cell(cell.H, cell.origin, cell.get_pbc()); }), py::arg("cell"))
        .def("set_pbc", &Cell::set_pbc, "Set the cell pbc flags along the 3 dimensions")
        .def_readonly("h", &Cell::H, "Cell matrix")
        .def_readonly("origin", &Cell::origin, "Origin of the cell")
        .def("center", &Cell::center, "Returns the center of the cell")
        .def("closest_image", (std::vector<Vec3> (Cell::*)(std::vector<Vec3>&, std::vector<Vec3>&)) &Cell::pbc_position_array, 
             "Returns the closest image of an array of positions from another", py::arg("Rref"), py::arg("R"))
        .def("closest_image", (std::vector<Vec3> (Cell::*)(Vec3&, std::vector<Vec3>&)) &Cell::pbc_position_array, 
             "Returns the closest image of an array of positions from a reference position", py::arg("Rref"), py::arg("R"))
        .def("closest_image", (Vec3 (Cell::*)(Vec3&, Vec3&)) &Cell::pbc_position, 
             "Returns the closest image of a position from another", py::arg("Rref"), py::arg("R"))
        .def("pbc_position", (Vec3 (Cell::*)(Vec3&, Vec3&)) &Cell::pbc_position, 
             "Returns the closest image of a position from another (alias for closest_image)", py::arg("Rref"), py::arg("R"))
        .def("pbc_fold", &Cell::pbc_fold_array, "Fold an array of positions to the primary cell")
        .def("real_position", &Cell::real_position, "Return the real position of a scaled coordinate")
        .def("scaled_position", &Cell::scaled_position, "Return the scaled coordinate of a real position")
        .def("is_inside", (bool (Cell::*)(Vec3&)) &Cell::is_inside, "Checks if a position is inside the primary cell")
        .def("are_inside", (std::vector<bool> (Cell::*)(std::vector<Vec3>&)) &Cell::is_inside_array, "Checks if an array of positions are inside the primary cell")
        .def("is_triclinic", &Cell::is_triclinic, "Returns if the box is triclinic")
        .def("is_periodic", &Cell::get_pbc, "Get the cell pbc flags along the 3 dimensions")
        .def("get_bounds", &Cell::get_bounds, "Get the (orthorombic) bounds of the cell")
        .def("volume", &Cell::volume, "Returns the volume of the cell");
    
    py::class_<NodeTag>(m, "NodeTag")
        .def(py::init<int, int>(), py::arg("domain"), py::arg("index"))
        .def_readwrite("domain", &NodeTag::domain, "Domain index")
        .def_readwrite("index", &NodeTag::index, "Local index");
    
    py::class_<DisNode>(m, "DisNode")
        .def(py::init<const Vec3&, int>(), py::arg("pos"), py::arg("constraint"))
        .def_readwrite("tag", &DisNode::tag, "Node tag (domain,index)")
        .def_readwrite("constraint", &DisNode::constraint, "Node constraint flag")
        .def_readwrite("pos", &DisNode::pos, "Node position (x,y,z)");
    
    py::class_<DisSeg>(m, "DisSeg")
        .def(py::init<int, int, const Vec3&, const Vec3&>(), py::arg("n1"), py::arg("n2"), py::arg("burg"), py::arg("plane")=Vec3(0.0))
        .def_readwrite("n1", &DisSeg::n1, "Segment start node index")
        .def_readwrite("n2", &DisSeg::n2, "Segment end node index")
        .def_readwrite("burg", &DisSeg::burg, "Segment Burgers vector")
        .def_readwrite("plane", &DisSeg::plane, "Segment plane normal");
    
    py::class_<Conn>(m, "Conn")
        .def(py::init<>())
        .def_readwrite("num", &Conn::num, "Number of connections")
        .def("node", [](Conn& conn, int i) -> int { return conn.node[i]; })
        .def("seg", [](Conn& conn, int i) -> int { return conn.seg[i]; })
        .def("order", [](Conn& conn, int i) -> int { return conn.order[i]; })
        .def("add_connection", (bool (Conn::*)(int, int, int)) &Conn::add_connection, "Add a connection",
             py::arg("node"), py::arg("seg"), py::arg("order"))
        .def("remove_connection", &Conn::remove_connection, "Remove a connection", py::arg("i"));
    
    py::class_<SerialDisNet>(m, "SerialDisNet")
        .def(py::init<const Cell&>(), py::arg("cell"))
        .def_readwrite("cell", &SerialDisNet::cell)
        .def("_maxindex", [](SerialDisNet& net) { return net.maxindex; })
        .def("_recycled_indices", [](SerialDisNet& net) {
            std::stack<int> s = net.recycled_indices;
            std::vector<int> vec;
            while (!s.empty()) { vec.push_back(s.top()); s.pop(); }
            return vec;
        })
        .def("number_of_nodes", &SerialDisNet::number_of_nodes)
        .def("number_of_segs", &SerialDisNet::number_of_segs)
        .def("dislocation_density", &SerialDisNet::dislocation_density)
        .def("nodes", [](SerialDisNet& net, int i) -> DisNode& {
            if (i < 0 || i >= net.number_of_nodes()) ExaDiS_fatal("Error: invalid node index %d in nodes()\n", i);
            return net.nodes[i];
        }, py::return_value_policy::reference_internal)
        .def("segs", [](SerialDisNet& net, int i) -> DisSeg& {
            if (i < 0 || i >= net.number_of_segs()) ExaDiS_fatal("Error: invalid seg index %d in segs()\n", i);
            return net.segs[i];
        }, py::return_value_policy::reference_internal)
        .def("conn", [](SerialDisNet& net, int i) -> Conn& {
            if (i < 0 || i >= net.number_of_nodes()) ExaDiS_fatal("Error: invalid node index %d in conn()\n", i);
            return net.conn[i];
        }, py::return_value_policy::reference_internal)
        .def("find_connection", &SerialDisNet::find_connection)
        .def("generate_connectivity", &SerialDisNet::generate_connectivity)
        .def("_add_node", (void (SerialDisNet::*)(const Vec3&, int)) &SerialDisNet::add_node,
             "Add node (x,y,z[,constraint]) to the network", py::arg("pos"), py::arg("constraint")=(int)UNCONSTRAINED)
        .def("_add_seg", (void (SerialDisNet::*)(int, int, const Vec3&, const Vec3&)) &SerialDisNet::add_seg,
             "Add segment (n1,n2,burg[,plane]) to the network", py::arg("n1"), py::arg("n2"), py::arg("burg"), py::arg("plane")=Vec3(0.0))
        .def("move_node", &SerialDisNet::move_node)
        .def("split_seg", &SerialDisNet::split_seg, py::arg("seg_index"), py::arg("new_pos"), py::arg("update_conn")=true)
        .def("split_node", &SerialDisNet::split_node)
        .def("merge_nodes", &SerialDisNet::merge_nodes)
        .def("merge_nodes_position", &SerialDisNet::merge_nodes_position)
        .def("remove_segs", &SerialDisNet::remove_segs)
        .def("remove_nodes", &SerialDisNet::remove_nodes)
        .def("purge_network", &SerialDisNet::purge_network)
        .def("update", &SerialDisNet::update, "Update network memory after modifications");
    
    py::class_<SerialDisNet::DisLinks>(m, "DisLinks")
        .def_readwrite("number_of_links", &SerialDisNet::DisLinks::number_of_links)
        .def_readwrite("links_segs", &SerialDisNet::DisLinks::links_segs)
        .def_readwrite("links_nodes", &SerialDisNet::DisLinks::links_nodes)
        .def_readwrite("segs_link", &SerialDisNet::DisLinks::segs_link);

    py::class_<ExaDisNet>(m, "ExaDisNet")
        .def(py::init<>())
        .def(py::init<Cell&, std::vector<std::vector<double> >&, std::vector<std::vector<double> >&>(),
             py::arg("cell"), py::arg("nodes"), py::arg("segs"))
        .def("import_data", &ExaDisNet::import_data, "Set the network with (cell,nodes,segs) data",
             py::arg("cell"), py::arg("nodes"), py::arg("segs"))
        .def("number_of_nodes", &ExaDisNet::number_of_nodes, "Returns the number of nodes in the network")
        .def("number_of_segs", &ExaDisNet::number_of_segs, "Returns the number of segments in the network")
        .def("is_sane", &ExaDisNet::is_sane, "Checks if the network is sane")
        .def("set_cell", &ExaDisNet::set_cell, "Set the cell containing the network")
        .def("get_cell", &ExaDisNet::get_cell, "Get the cell containing the network")
        .def("get_nodes_array", &ExaDisNet::get_nodes_array, "Get the list of nodes (dom,id,x,y,z,constraint) of the network")
        .def("get_segs_array", &ExaDisNet::get_segs_array, "Get the list of segments (n1,n2,burg,plane) of the network")
        .def("get_forces", &ExaDisNet::get_forces, "Get the list of node forces (fx,fy,fz) of the network")
        .def("get_velocities", &ExaDisNet::get_velocities, "Get the list of node velocities (vx,vy,vz) of the network")
        .def("set_positions", &ExaDisNet::set_positions, "Set the list of node positions (x,y,z) of the network")
        .def("set_forces", &ExaDisNet::set_forces, "Set the list of node forces (fx,fy,fz) of the network")
        .def("set_velocities", &ExaDisNet::set_velocities, "Set the list of node velocities (vx,vy,vz) of the network")
        .def("write_data", &ExaDisNet::write_data, "Write network in ParaDiS format")
        .def("get_plastic_strain", &ExaDisNet::get_plastic_strain, "Returns plastic strain as computed since the last integration step")
        .def("physical_links", &ExaDisNet::physical_links, "Returns the list of segments for each physical dislocation link",
             py::arg("physical_nodes")=std::vector<int>())
        .def("_get_crystal", &ExaDisNet::get_crystal, "Get the Crystal object",
             py::return_value_policy::reference_internal)
        .def("_get_serial_network", &ExaDisNet::get_serial_network, "Get the SerialDisNet object",
             py::return_value_policy::reference_internal);
        
    py::class_<SystemBind, ExaDisNet>(m, "System")
        .def(py::init<ExaDisNet, Params>())
        .def("set_neighbor_cutoff", &SystemBind::set_neighbor_cutoff, "Set set_neighbor cutoff of the system")
        .def("set_applied_stress", &SystemBind::set_applied_stress, "Set applied stress of the system (xx,yy,zz,yz,xz,xy)")
        .def("print_timers", &SystemBind::print_timers, "Print simulation timers", py::arg("timetot")=-1.0, py::arg("dev")=false);
    
    py::class_<IntegratorTrapezoid::Params>(m, "Integrator_Trapezoid_Params")
        .def(py::init<>());
    py::class_<IntegratorMulti<IntegratorTrapezoid>::Params>(m, "Integrator_Trapezoid_Multi_Params")
        .def(py::init<int>(), py::arg("multi"));
    py::class_<IntegratorRKF::Params>(m, "Integrator_RKF_Params")
        .def(py::init<>())
        .def(py::init<double, double>(), py::arg("rtolth"), py::arg("rtolrel"));
    py::class_<IntegratorMulti<IntegratorRKF>::Params>(m, "Integrator_RKF_Multi_Params")
        .def(py::init<int>(), py::arg("multi"))
        .def(py::init<IntegratorRKF::Params, int>(), py::arg("intparams"), py::arg("multi"));
    py::class_<IntegratorSubcycling::Params>(m, "Integrator_Subcycling_Params")
        .def(py::init([](std::vector<double> rgroups, double rtolth, double rtolrel, std::string fstats) {
            IntegratorSubcycling::Params* p = new IntegratorSubcycling::Params(rgroups, IntegratorRKFSubcycling::Params(rtolth, rtolrel));
            p->fstats = fstats; return p;
        }), py::arg("rgroups"), py::arg("rtolth")=1.0, py::arg("rtolrel")=0.1, py::arg("fstats")="");
        
    py::class_<Topology::Params>(m, "Topology_Params")
        .def(py::init<double>(), py::arg("splitMultiNodeAlpha"));
    
    py::class_<RemeshSerial::Params>(m, "Remesh_Params")
        .def(py::init<bool, int>(), py::arg("remove_small_loops"), py::arg("coarsen_mode"));
    
    // Utility
    m.def("initialize", &initialize, "Initialize the python binding module",
          py::arg("num_threads")=-1, py::arg("device_id")=0, py::arg("verbose")=true);
    m.def("finalize", &finalize, "Finalize the python binding module");
    
    // Read / Generate
    m.def("read_paradis", &read_paradis_system, "Read ParaDiS data file", py::arg("file"), py::arg("verbose")=true);
    m.def("generate_prismatic_config", (ExaDisNet (*)(Crystal, double, int, double, double, int, bool)) &generate_prismatic_config_system,
          "Generate a configuration made of prismatic loops",
          py::arg("crystal"), py::arg("Lbox"), py::arg("numsources"), py::arg("radius"), py::arg("maxseg")=-1, py::arg("seed")=1234, py::arg("uniform")=false);
    m.def("generate_prismatic_config", (ExaDisNet (*)(Crystal, Cell, int, double, double, int, bool)) &generate_prismatic_config_system,
          "Generate a configuration made of prismatic loops",
          py::arg("crystal"), py::arg("cell"), py::arg("numsources"), py::arg("radius"), py::arg("maxseg")=-1, py::arg("seed")=1234, py::arg("uniform")=false);
    
    // FORCE MODULE
    auto force_m = m.def_submodule("Force", "Force module");
    
    // Force
    py::class_<Force>(force_m, "Force")
        .def("name", &Force::name, "Get force name");
    
    // CORE_SELF_PKEXT
    py::class_<ForceType::CORE_SELF_PKEXT, Force> force_core(force_m, "CORE_SELF_PKEXT");
    py::class_<ForceType::CORE_SELF_PKEXT::Params>(force_core, "Params")
        .def(py::init<double, double>(), py::arg("Ecore")=-1.0, py::arg("Ecore_junc_fact")=1.0);
    
    // COREMD_SELF_PKEXT
    py::class_<ForceType::COREMD_SELF_PKEXT, Force> force_coremd(force_m, "COREMD_SELF_PKEXT");
    py::class_<ForceType::COREMD_SELF_PKEXT::Params>(force_coremd, "Params")
        .def(py::init<double, int, std::vector<double>, int, std::vector<double>>(),
             py::arg("rc"), py::arg("porder0"), py::arg("pcoeffs0"), py::arg("porder1"), py::arg("pcoeffs1"));
    
    // BRUTE_FORCE_N2
    py::class_<ForceType::BRUTE_FORCE_N2, Force> force_n2(force_m, "BRUTE_FORCE_N2");
    py::class_<ForceType::BRUTE_FORCE_N2::Params>(force_n2, "Params")
        .def(py::init<>());
    
    // FORCE_SEGSEG_ISO
    py::class_<ForceType::FORCE_SEGSEG_ISO, Force> force_segsegiso(force_m, "SEGSEG_ISO");
    py::class_<ForceType::FORCE_SEGSEG_ISO::Params>(force_segsegiso, "Params")
        .def(py::init<double>(), py::arg("cutoff"));
    
    // FORCE_SEGSEG_ISO_FFT
    py::class_<ForceSegSegList<SegSegIsoFFT>, Force> force_segsegiso_fft(force_m, "SEGSEG_ISO_FFT");
    py::class_<ForceSegSegList<SegSegIsoFFT>::Params>(force_segsegiso_fft, "Params")
        .def(py::init([](double cutoff, double rcgrid) {
            return new ForceSegSegList<SegSegIsoFFT>::Params(cutoff, SegSegIsoFFT::Params(rcgrid));
        }), py::arg("cutoff"), py::arg("rcgrid"));
    
    // ForceFFT
    py::class_<ForceFFT, Force> force_fft(force_m, "ForceFFT");
    py::class_<ForceFFT::Params>(force_fft, "Params")
        .def(py::init([](int Ngrid) {
            return new ForceFFT::Params(Ngrid);
        }), py::arg("Ngrid"))
        .def(py::init([](std::vector<int> Ngrid) {
            return new ForceFFT::Params(Ngrid[0], Ngrid[1], Ngrid[2]);
        }), py::arg("Ngrid"));
    force_fft
        .def_static("make", [](Params& params, ForceFFT::Params& fparams, Cell& cell) {
            return make_force<ForceFFT>(params, fparams, cell);
        }, py::arg("params"), py::arg("fparams"), py::arg("cell"))
        .def("get_neighbor_cutoff", &ForceFFT::get_neighbor_cutoff, "Returns the neighbor cutoff used in ForceFFT")
        .def("get_rcgrid", &ForceFFT::get_rcgrid, "Returns the grid cutoff used in ForceFFT")
        .def("interpolate_stress", &ForceFFT::interpolate_stress_array, "Interpolates stress at query positions from FFT grid values", py::arg("R"))
        .def("export_stress_gridval", &ForceFFT::export_stress_gridval, "Exports grid stress values");
    
    // LINE_TENSION_MODEL
    py::class_<ForceType::LINE_TENSION_MODEL, Force> force_lt(force_m, "LINE_TENSION_MODEL");
    force_lt
        .def_static("make", [](Params& params, ForceType::CORE_SELF_PKEXT::Params& coreparams) {
            return make_force<ForceType::LINE_TENSION_MODEL>(params, coreparams, Cell());
        }, py::arg("params"), py::arg("coreparams"));
    
    // CUTOFF_MODEL
    py::class_<ForceType::CUTOFF_MODEL, Force> force_cutoff(force_m, "CUTOFF_MODEL");
    py::class_<ForceType::CUTOFF_MODEL::Params>(force_cutoff, "Params")
        .def(py::init([](ForceType::CORE_SELF_PKEXT::Params coreparams, double cutoff) {
            return new ForceType::CUTOFF_MODEL::Params(coreparams, ForceType::FORCE_SEGSEG_ISO::Params(cutoff));
        }), py::arg("coreparams"), py::arg("cutoff"));
    force_cutoff
        .def_static("make", [](Params& params, ForceType::CUTOFF_MODEL::Params& fparams) {
            return make_force<ForceType::CUTOFF_MODEL>(params, fparams, Cell());
        }, py::arg("params"), py::arg("fparams"));
    
    // DDD_FFT_MODEL
    py::class_<ForceType::DDD_FFT_MODEL, Force> force_ddd_fft(force_m, "DDD_FFT_MODEL");
    py::class_<ForceType::DDD_FFT_MODEL::Params>(force_ddd_fft, "Params")
        .def(py::init([](ForceType::CORE_SELF_PKEXT::Params coreparams, std::vector<int> Ngrid) {
            return new ForceType::DDD_FFT_MODEL::Params(coreparams,
                ForceType::LONG_FFT_SHORT_ISO::Params(Ngrid[0], Ngrid[1], Ngrid[2]));
        }), py::arg("coreparams"), py::arg("Ngrid"));
    force_ddd_fft
        .def_static("make", [](Params& params, ForceType::DDD_FFT_MODEL::Params& fparams, Cell& cell) {
            return make_force<ForceType::DDD_FFT_MODEL>(params, fparams, cell);
        }, py::arg("params"), py::arg("fparams"), py::arg("cell"));
    
    // SUBCYCLING_MODEL
    py::class_<ForceType::SUBCYCLING_MODEL, Force> force_subcycl(force_m, "SUBCYCLING_MODEL");
    py::class_<ForceType::SUBCYCLING_MODEL::Params>(force_subcycl, "Params")
        .def(py::init([](ForceType::CORE_SELF_PKEXT::Params coreparams, std::vector<int> Ngrid, bool drift, bool flong_group0) {
            ForceType::SUBCYCLING_MODEL::Params* subcycparams = new ForceType::SUBCYCLING_MODEL::Params(Ngrid[0], Ngrid[1], Ngrid[2], drift, flong_group0);
            subcycparams->FSegParams = coreparams;
            return subcycparams;
        }), py::arg("coreparams"), py::arg("Ngrid"), py::arg("drift")=false, py::arg("flong_group0")=true);
    force_subcycl
        .def_static("make", [](Params& params, ForceType::SUBCYCLING_MODEL::Params& fparams, Cell& cell) {
            return make_force<ForceType::SUBCYCLING_MODEL>(params, fparams, cell);
        }, py::arg("params"), py::arg("fparams"), py::arg("cell"));
    
    // Force types bound outside of this file (e.g. packages)
    ForceBindingRegistry::bind_all(force_m);

    // GLOBAL_MODEL
    py::class_<ForceType::GLOBAL_MODEL, Force> force_global(force_m, "GLOBAL_MODEL");
    force_global
        .def_static("make", [](Params& params, py::dict& fparams, Cell& cell) {
            return make_force_global(params, fparams, cell);
        }, py::arg("params"), py::arg("fparams"), py::arg("cell"));
    // Names of the force contributions available in the force_list
    force_global.attr("available_forces") = global_force_list();
    
    // ForcePython
    py::class_<ForcePython, Force> force_python(force_m, "ForcePython");
    force_python
        .def_static("make", [](Params& params, py::object pyforce) {
            params.check_params();
            Force* force = exadis_new<ForcePython>(pyforce);
            return ForceBind(force, ForceBind::PYTHON_MODEL, params);
        }, py::arg("params"), py::arg("force"));
    
    // ForceBind
    py::class_<ForceBind>(m, "ForceBind")
        .def_readonly("force", &ForceBind::force, "Force object")
        .def_readonly("neighbor_cutoff", &ForceBind::neighbor_cutoff, "Neighbor cutoff")
        .def("_pre_compute", &ForceBind::pre_compute, "Pre-compute force of the system")
        .def("_compute", &ForceBind::compute, "Compute force of the system")
        .def("_get_force_fft", &ForceBind::get_force_fft, "Return internal ForceFFT object", py::return_value_policy::reference_internal)
        .def("compute_force", &ForceBind::compute_force, "Wrapper to compute nodal forces of the system",
             py::arg("net"), py::arg("applied_stress")=std::vector<double>(6, 0.0), py::arg("pre_compute")=true)
        .def("pre_compute_force", &ForceBind::pre_compute_force, "Wrapper to perform pre-computations before compute_node_force()",
             py::arg("net"))
        .def("compute_node_force", &ForceBind::compute_node_force, "Wrapper to compute the force on a single node",
             py::arg("net"), py::arg("i"), py::arg("applied_stress"), py::arg("match_global")=false);
    
    // Force wrappers
    m.def("compute_force_n2", &compute_force_n2, "Compute elastic forces using the brute-force N^2 calculation",
          py::arg("net"), py::arg("mu"), py::arg("nu"), py::arg("a"));
    m.def("compute_force_cutoff", &compute_force_cutoff, "Compute elastic forces using a segment pair cutoff",
          py::arg("net"), py::arg("mu"), py::arg("nu"), py::arg("a"), py::arg("cutoff"), py::arg("maxseg")=0.0);
    m.def("compute_force_segseglist", &compute_force_segseglist, "Compute elastic forces given a list of segment pairs",
          py::arg("net"), py::arg("mu"), py::arg("nu"), py::arg("a"), py::arg("segseglist"));
    
    // Mobility
    py::class_<MobilityBind>(m, "Mobility")
        .def(py::init<>())
        .def("name", &MobilityBind::name, "Return mobility name")
        .def("non_linear", &MobilityBind::non_linear, "Return mobility non-linear flag")
        .def("compute", &MobilityBind::compute, "Compute mobility of the system");
    
    MobilityBindingRegistry::bind_all(m);
    
    m.def("make_mobility", [](const std::string& name, Params& params, py::dict mobparams) {
              auto fn = ExaDiS::pybind::MobilityFactoryRegistry::get(name);
              if (!fn) throw py::value_error("Unknown mobility name: " + name);
              return (*fn)(params, mobparams);
          }, py::arg("name"), py::arg("params"), py::arg("mobparams"), "Instantiate a mobility by name");
    m.def("make_mobility_python", &make_mobility_python, "Instantiate a python-based mobility model",
          py::arg("params"), py::arg("mobility"));
    
    m.def("compute_mobility", &compute_mobility, "Wrapper to compute nodal velocities",
          py::arg("net"), py::arg("mobility"), py::arg("nodeforces"), py::arg("nodetags")=std::vector<NodeTag>());
    m.def("compute_node_mobility", &compute_node_mobility, "Wrapper to compute the mobility of a single node",
          py::arg("net"), py::arg("i"), py::arg("mobility"), py::arg("fi"));
    
    // Integrator
    py::class_<IntegratorBind>(m, "Integrator")
        .def(py::init<>())
        .def("integrate", &IntegratorBind::integrate, "Integrate the system");
    m.def("make_integrator_trapezoid", &make_integrator<IntegratorTrapezoid>, "Instantiate a trapezoid integrator",
          py::arg("params"), py::arg("intparams"), py::arg("force"), py::arg("mobility"));
    m.def("make_integrator_trapezoid_multi", &make_integrator<IntegratorMulti<IntegratorTrapezoid> >, "Instantiate a multi-step trapezoid integrator",
          py::arg("params"), py::arg("intparams"), py::arg("force"), py::arg("mobility"));
    m.def("make_integrator_rkf", &make_integrator<IntegratorRKF>, "Instantiate a RKF integrator",
          py::arg("params"), py::arg("intparams"), py::arg("force"), py::arg("mobility"));
    m.def("make_integrator_rkf_multi", &make_integrator<IntegratorMulti<IntegratorRKF> >, "Instantiate a multi-step RKF integrator",
          py::arg("params"), py::arg("intparams"), py::arg("force"), py::arg("mobility"));
    m.def("make_integrator_subcycling", &make_integrator<IntegratorSubcycling>, "Instantiate a subcycling integrator",
          py::arg("params"), py::arg("intparams"), py::arg("force"), py::arg("mobility"));
    m.def("integrate", &integrate, "Wrapper to perform a time-integration step",
          py::arg("net"), py::arg("integrator"), py::arg("nodevels"), py::arg("applied_stress"), py::arg("nodetags")=std::vector<NodeTag>());
    
    m.def("integrate_euler", &integrate_euler, "Time-integrate positions using the euler integrator",
          py::arg("net"), py::arg("params"), py::arg("dt"), py::arg("nodevels"), py::arg("nodetags")=std::vector<NodeTag>());
    
    // Collision
    py::class_<CollisionBind>(m, "Collision")
        .def(py::init<>())
        .def("handle", &CollisionBind::handle, "Handle collision of the system");
    m.def("make_collision", &make_collision, "Instantiate a collision class", py::arg("collision_mode"), py::arg("params"));
    m.def("handle_collision", &handle_collision, "Wrapper to handle collisions",
          py::arg("net"), py::arg("collision"), py::arg("xold")=std::vector<Vec3>(), py::arg("dt")=0.0);
    
    // Topology
    py::class_<TopologyBind>(m, "Topology")
        .def(py::init<>())
        .def("handle", &TopologyBind::handle, "Handle topology of the system");
    m.def("make_topology", &make_topology, "Instantiate a topology class",
          py::arg("topology_mode"), py::arg("params"), py::arg("topolparams"), py::arg("force"), py::arg("mobility"));
    m.def("handle_topology", &handle_topology, "Wrapper to handle topological operations",
          py::arg("net"), py::arg("topology"), py::arg("dt"));
    
    // Remesh
    py::class_<RemeshBind>(m, "Remesh")
        .def(py::init<>())
        .def("remesh", &RemeshBind::remesh, "Remesh the system");
    m.def("make_remesh", &make_remesh, "Instantiate a remesh class",
          py::arg("remesh_rule"), py::arg("params"), py::arg("remeshparams"));
    m.def("remesh", &remesh, "Wrapper to remesh the network",
          py::arg("net"), py::arg("remesh"));
    
    // Cross-slip
    py::class_<CrossSlipBind>(m, "CrossSlip")
        .def(py::init<>())
        .def("handle", &CrossSlipBind::handle, "Handle cross-slip operations of the system");
    m.def("make_cross_slip", &make_cross_slip, "Instantiate a cross-slip class",
          py::arg("cross_slip_mode"), py::arg("params"), py::arg("force"));
    m.def("handle_cross_slip", &handle_cross_slip, "Wrapper to handle cross-slip operations",
          py::arg("net"), py::arg("cross_slip"));

    
    // Driver
    py::class_<ExaDiSApp>(m, "ExaDiSApp");
    py::class_<Driver, ExaDiSApp> driver(m, "Driver");
    driver.def(py::init<>())
          .def(py::init<const SystemBind&>(), py::arg("system"))
          .def_readwrite("outputdir", &Driver::outputdir, "Output directory path for the simulation")
          .def("update_state", &Driver::update_state, "Update the state dictionary with simualtion state")
          .def("read_restart", &Driver::read_restart_driver, "Read restart file")
          .def("set_system", &Driver::set_system_driver, "Set system for the simulation", py::arg("system"))
          .def("set_modules", &Driver::set_modules_driver, "Set modules for the simulation",
               py::arg("force"), py::arg("mobility"), py::arg("integrator"), py::arg("collision"),
               py::arg("topology"), py::arg("remesh"), py::arg("cross_slip")=CrossSlipBind())
          .def("set_simulation", &Driver::set_simulation, "Set things up before running the simulation", py::arg("restart")="")
          .def("initialize", &Driver::initialize, "Initialize simulation", py::arg("ctrl"), py::arg("check_modules")=true)
          .def("step", &Driver::step, "Execute a simulation step")
          .def("run", &Driver::run, "Run the simulation")
          .def("oprec_replay", &Driver::oprec_replay, "Replay the simulation from OpRec files");
    // Driver control
    py::class_<Driver::Control>(driver, "Control")
        .def(py::init<>())
        .def_readwrite("nsteps", &Driver::Control::nsteps, "Number of steps or stepper object")
        .def_readwrite("loading", &Driver::Control::loading, "Loading type")
        .def_readwrite("erate", &Driver::Control::erate, "Loading rate")
        .def_readwrite("edir", &Driver::Control::edir, "Loading direction")
        .def_readwrite("appstress", &Driver::Control::appstress, "Applied stress")
        .def_readwrite("rotation", &Driver::Control::rotation, "Enable crystal rotation")
        .def_readwrite("printfreq", &Driver::Control::printfreq, "Print frequency")
        .def_readwrite("propfreq", &Driver::Control::propfreq, "Properties output frequency")
        .def_readwrite("outfreq", &Driver::Control::outfreq, "Configuration and restart output frequency")
        .def_readwrite("outfreqdt", &Driver::Control::outfreqdt, "Configuration and restart output time frequency")
        .def("set_props", &Driver::Control::set_props, "Set property fields for the output")
        .def_readwrite("oprecwritefreq", &Driver::Control::oprecwritefreq, "OpRec write frequency")
        .def_readwrite("oprecfilefreq", &Driver::Control::oprecfilefreq, "OpRec new file frequency")
        .def_readwrite("oprecposfreq", &Driver::Control::oprecposfreq, "OpRec nodal positions save frequency");
    py::enum_<Driver::Loadings>(driver, "Loadings")
        .value("STRESS_CONTROL", Driver::Loadings::STRESS_CONTROL)
        .value("STRAIN_RATE_CONTROL", Driver::Loadings::STRAIN_RATE_CONTROL)
        .export_values();
    // Driver stepper
    py::class_<Driver::Stepper> stepper(driver, "Stepper");
    stepper.def(py::init<int, int>())
           .def(py::init<int, double>())
           .def("iterate", &Driver::Stepper::iterate, "Iterate a simulation step");
    driver.def("NUM_STEPS", &Driver::NUM_STEPS, "Iterate to a number of steps")
          .def("MAX_STEPS", &Driver::MAX_STEPS, "Iterate to a maximum number of steps")
          .def("MAX_STRAIN", &Driver::MAX_STRAIN, "Iterate to a maximum strain")
          .def("MAX_TIME", &Driver::MAX_TIME, "Iterate to a maximum simulation time")
          .def("MAX_WALLTIME", &Driver::MAX_WALLTIME, "Iterate to a maximum wall clock time");
    
    // Modules
    ModuleBindingRegistry::bind_all(m);
}

} } // namespace ExaDiS::pybind
