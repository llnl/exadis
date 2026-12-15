/*---------------------------------------------------------------------------
 *
 *	ExaDiS python binding registry mechanisms
 *
 *	Nicolas Bertin
 *	bertin1@llnl.gov
 *
 *-------------------------------------------------------------------------*/

#ifdef EXADIS_PYBIND

#pragma once
#ifndef EXADIS_PYBIND_REGISTRY_H
#define EXADIS_PYBIND_REGISTRY_H

#include <map>
#include <string>
#include <unordered_map>
#include <pybind11/pybind11.h>

namespace py = pybind11;

// Helper to make unique names
#define EXADIS_CONCAT_INNER(a, b) a##b
#define EXADIS_CONCAT(a, b) EXADIS_CONCAT_INNER(a, b)

/*---------------------------------------------------------------------------
 *
 *    Submodules registry
 *
 *-------------------------------------------------------------------------*/
namespace ExaDiS { namespace pybind {

using PybindInitModule = void(*)(py::module_&);
struct ModuleBindingRegistry {
    static std::vector<PybindInitModule>& registry() {
        static std::vector<PybindInitModule> r;
        return r;
    }

    static void add(PybindInitModule s) {
        registry().push_back(s);
    }

    static void bind_all(py::module_& m) {
        for (auto s : registry()) {
            s(m);
        }
    }
};

} } // namespace ExaDiS::pybind

#define EXADIS_MODULE_BINDING(BinderName)                                               \
    namespace ExaDiS { namespace pybind {                                               \
        static inline void EXADIS_CONCAT(bind_, BinderName)(py::module& m);             \
        struct EXADIS_CONCAT(ModuleRegistrar_, BinderName) {                            \
            EXADIS_CONCAT(ModuleRegistrar_, BinderName)() {                             \
                ModuleBindingRegistry::add(&EXADIS_CONCAT(bind_, BinderName));          \
            }                                                                           \
        } EXADIS_CONCAT(_module_registrar_, BinderName);                                \
    } }                                                                                 \
    static inline void ExaDiS::pybind::EXADIS_CONCAT(bind_, BinderName)(py::module& m)


/*---------------------------------------------------------------------------
 *
 *    Mobility registry
 *
 *-------------------------------------------------------------------------*/
namespace ExaDiS { namespace pybind {

// Registry that deduplicates by a string key
// for safety if headers are included in multiple TUs.
using PybindMobFn = void (*)(py::module&);
struct MobilityBindingRegistry {
    static std::unordered_map<std::string, PybindMobFn>& map() {
        static std::unordered_map<std::string, PybindMobFn> m;
        return m;
    }

    static void add(const std::string& name, PybindMobFn fn) {
        auto& m = map();
        if (m.find(name) == m.end()) m.emplace(name, fn);
    }

    static void bind_all(py::module& m) {
        for (auto& kv : map()) kv.second(m);
    }
};

// Registry for factories keyed by python mobility name
using FactoryFn = MobilityBind (*)(Params&, py::dict);
struct MobilityFactoryRegistry {
    static std::unordered_map<std::string, FactoryFn>& map() {
        static std::unordered_map<std::string, FactoryFn> m;
        return m;
    }
    static void add(const std::string& name, FactoryFn fn) {
        auto& m = map();
        if (m.find(name) == m.end()) m.emplace(name, fn);
    }
    static FactoryFn* get(const std::string& name) {
        auto& m = map();
        auto it = m.find(name);
        return it == m.end() ? nullptr : &it->second;
    }
};

} } // namespace ExaDiS::pybind

#define EXADIS_MOBILITY(BinderName, MobilityTypeT)                                            \
    namespace ExaDiS { namespace pybind {                                                     \
        /* Generic factory for name-based creation */                                         \
        static MobilityBind EXADIS_CONCAT(factory_, BinderName)(Params& params,               \
                                                                py::dict mobparams) {         \
            return make_mobility<MobilityType::MobilityTypeT>(params, mobparams);             \
        }                                                                                     \
        static inline void EXADIS_CONCAT(bind_, BinderName)(py::module& m);                   \
        struct EXADIS_CONCAT(MobilityRegistrar_, BinderName) {                                \
            EXADIS_CONCAT(MobilityRegistrar_, BinderName)() {                                 \
                MobilityBindingRegistry::add(#BinderName, &EXADIS_CONCAT(bind_, BinderName)); \
                MobilityFactoryRegistry::add(#MobilityTypeT,                                  \
                                             &EXADIS_CONCAT(factory_, BinderName));           \
            }                                                                                 \
        };                                                                                    \
        static EXADIS_CONCAT(MobilityRegistrar_, BinderName)                                  \
            EXADIS_CONCAT(_mobility_registrar_instance_, BinderName);                         \
    } }                                                                                       \
    static inline void ExaDiS::pybind::EXADIS_CONCAT(bind_, BinderName)(py::module& m){}


/*---------------------------------------------------------------------------
 *
 *    Force registry
 *
 *    Python bindings of force types defined outside of the core binding
 *    module (e.g. force contributions of packages), registered with
 *
 *        EXADIS_FORCE_BINDING(FNAME) {
 *            py::class_<ForceType::FNAME, Force> f(m, "FNAME");
 *            py::class_<ForceType::FNAME::Params>(f, "Params")
 *                .def(py::init<...>(), ...);
 *        }
 *
 *    where m is the pyexadis.Force submodule. Bindings are called in the
 *    order of their names, after the core force bindings. The Params class
 *    of a GLOBAL_MODEL force contribution must be bound, so that its
 *    parameters can be given as a dict in the force_list.
 *
 *-------------------------------------------------------------------------*/
namespace ExaDiS { namespace pybind {

// Registry that deduplicates by name since the
// headers are included in multiple TUs
using PybindForceFn = void (*)(py::module&);
struct ForceBindingRegistry {
    static std::map<std::string, PybindForceFn>& map() {
        static std::map<std::string, PybindForceFn> m;
        return m;
    }

    static void add(const std::string& name, PybindForceFn fn) {
        auto& m = map();
        if (m.find(name) == m.end()) m.emplace(name, fn);
    }

    static void bind_all(py::module& m) {
        for (auto& kv : map()) kv.second(m);
    }
};

} } // namespace ExaDiS::pybind

#define EXADIS_FORCE_BINDING(BinderName)                                                \
    namespace ExaDiS { namespace pybind {                                               \
        struct EXADIS_CONCAT(ForceBinding_, BinderName) {                               \
            static void bind(py::module& m);                                            \
            EXADIS_CONCAT(ForceBinding_, BinderName)() {                                \
                ForceBindingRegistry::add(#BinderName,                                  \
                                          &EXADIS_CONCAT(ForceBinding_, BinderName)::bind); \
            }                                                                           \
        };                                                                              \
        static EXADIS_CONCAT(ForceBinding_, BinderName)                                 \
            EXADIS_CONCAT(_force_binding_instance_, BinderName);                        \
    } }                                                                                 \
    inline void ExaDiS::pybind::EXADIS_CONCAT(ForceBinding_, BinderName)::bind(py::module& m)


#endif // EXADIS_PYBIND_REGISTRY_H
#endif // EXADIS_PYBIND
