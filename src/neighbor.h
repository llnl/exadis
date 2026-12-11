/*---------------------------------------------------------------------------
 *
 *	ExaDiS
 *
 *	Nicolas Bertin
 *	bertin1@llnl.gov
 *
 *-------------------------------------------------------------------------*/

#pragma once
#ifndef EXADIS_NEIGHBOR_H
#define EXADIS_NEIGHBOR_H

#include "system.h"

namespace ExaDiS {

/*---------------------------------------------------------------------------
 *
 *    Class:        Neighbor
 *
 *-------------------------------------------------------------------------*/
class Neighbor {
public:
    enum NeiType {NeiNode, NeiSeg, NeiPos};
    
    Neighbor() {}
    Neighbor(System *system) {}
    virtual ~Neighbor() {}
    virtual const char* name() { return "NeighborNone"; }
};


/*---------------------------------------------------------------------------
 *
 *    Struct:       NeighborList
 *                  Data structure to hold a neighbor list with contiguous
 *                  neighbor access.
 *
 *-------------------------------------------------------------------------*/
struct NeighborList {
    typedef Kokkos::View<int*, T_memory_space> T_list;
    Kokkos::View<int64_t*, T_memory_space> beg;
    T_list count;
    T_list list;
    int64_t Ntotnei = 0;

    struct NeiListAccessor {
        NeighborList* neilist;
        KOKKOS_FORCEINLINE_FUNCTION
        int operator()(int i, const int& n) {
            int64_t beg = neilist->beg(i);
            return neilist->list(beg+n);
        }
    };
    NeiListAccessor a_list;
    
    KOKKOS_INLINE_FUNCTION T_list::pointer_type get_count() { return count.data(); }
    KOKKOS_INLINE_FUNCTION NeiListAccessor get_nei() { return a_list; }
    
    NeighborList() {
        a_list.neilist = this;
    }
};

} // namespace ExaDiS


// Available neighbor types
#include "neighbor_bin.h"
#include "neighbor_box.h"

#endif
