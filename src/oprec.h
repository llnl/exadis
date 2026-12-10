/*---------------------------------------------------------------------------
 *
 *  ExaDiS
 *
 *  OpRec module
 *
 *  This module implements functions to record all network / topolgical
 *  operations that are performed during the course of a simulation.
 *  Using this data, a player implemented in the driver class can re-play 
 *  a simulation from previously saved OpRec files, bypassing all
 *  computations.
 *  It is also possible to attach a OpRecAnalysis class to the player
 *  to perform user-defined analyses of the network evolution.
 *
 *  Note: The OpRec output option (from the driver) uses 3 frequencies:
 *      - oprecwritefreq: frequency at which the list of operations stored
 *        in memory is dumped to the current oprec file (oprec.XXX.exadis).
 *      - oprecfilefreq: frequency at which new OpRec files are being
 *        created to dump further operations.
 *      - oprecposfreq: frequency at which nodal motion is recorded.
 *        A value of 1 means that the exact trajectory is saved.
 *        A value > 1 means that node positions are only saved every 
 *        oprecposfreq frame.
 *        A value of 0 means that only topological operations are recorded.
 *
 *  Nicolas Bertin
 *  bertin1@llnl.gov
 *
 *-------------------------------------------------------------------------*/

#pragma once
#ifndef EXADIS_OPREC_H
#define EXADIS_OPREC_H

#include "system.h"
#include <sstream>
#include <variant>

#define OPREC_VERSION "1.1"

namespace ExaDiS {

/*---------------------------------------------------------------------------
 *
 *    Struct:       OpRec
 *
 *-------------------------------------------------------------------------*/
struct OpRec {
    
    enum OpTypes {
        INITIALIZE = 0,
        TIME_INTEGRATE = 1,
        PLASTIC_STRAIN = 2,
        MOVE_NODE = 3,
        SPLIT_SEG = 4,
        MERGE_NODES = 5,
        SPLIT_MULTI_NODE = 6,
        UPDATE_SEG_PLANE = 7,
        PURGE_NETWORK = 8,
        UPDATE_OUTPUT = 9
    };
    
    struct Initialize {
        double version; std::string commname; Vec3i ndom;
        Initialize(const char* _commname, Vec3i _ndom) : commname(_commname), ndom(_ndom) {}
        Initialize(char* line) {
            int type; char buffer[100];
            sscanf(line, "%d %lf %99s %d %d %d",
                   &type, &version, buffer, &ndom.x, &ndom.y, &ndom.z);
            commname = std::string(buffer);
        }
        inline void write(FILE* fp) const {
            fprintf(fp, "%d %s %s %d %d %d\n",
                    INITIALIZE, OPREC_VERSION, commname.c_str(), ndom.x, ndom.y, ndom.z);
        }
    };
    
    struct TimeIntegrate {
        int rec_pos; double dt;
        TimeIntegrate(int _rec_pos, double _dt) : rec_pos(_rec_pos), dt(_dt) {}
        TimeIntegrate(char* line) {
            int type;
            sscanf(line, "%d %d %lf",
                   &type, &rec_pos, &dt);
        }
        inline void write(FILE* fp) const {
            fprintf(fp, "%d %d %e\n",
                    TIME_INTEGRATE, rec_pos, dt);
        }
    };
    
    struct PlasticStrain {
        double density; Mat33 dEp; Mat33 dWp;
        PlasticStrain(const Mat33& _dEp, const Mat33& _dWp, double _density) :
        dEp(_dEp), dWp(_dWp), density(_density) {}
        PlasticStrain(char* line) {
            int type;
            sscanf(line, "%d %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf %lf",
                   &type, &density,
                   &dEp[0][0], &dEp[0][1], &dEp[0][2],
                   &dEp[1][0], &dEp[1][1], &dEp[1][2],
                   &dEp[2][0], &dEp[2][1], &dEp[2][2],
                   &dWp[0][0], &dWp[0][1], &dWp[0][2],
                   &dWp[1][0], &dWp[1][1], &dWp[1][2],
                   &dWp[2][0], &dWp[2][1], &dWp[2][2]);
        }
        inline void write(FILE* fp) const {
            fprintf(fp, "%d %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e %e\n",
                    PLASTIC_STRAIN, density,
                    dEp.xx(), dEp.xy(), dEp.xz(),
                    dEp.yx(), dEp.yy(), dEp.yz(),
                    dEp.zx(), dEp.zy(), dEp.zz(),
                    dWp.xx(), dWp.xy(), dWp.xz(),
                    dWp.yx(), dWp.yy(), dWp.yz(),
                    dWp.zx(), dWp.zy(), dWp.zz());
        }
    };
    
    struct MoveNode {
        NodeTag tag; Vec3 pos;
        MoveNode(const NodeTag& _tag, const Vec3& _pos) : tag(_tag), pos(_pos) {}
        MoveNode(char* line) {
            int type;
            sscanf(line, "%d %d %d %lf %lf %lf",
                   &type, &tag.domain, &tag.index, &pos.x, &pos.y, &pos.z);
        }
        inline void write(FILE* fp) const {
            fprintf(fp, "%d %d %d %e %e %e\n",
                    MOVE_NODE, tag.domain, tag.index, pos.x, pos.y, pos.z);
        }
    };
    
    struct SplitSeg {
        NodeTag tag1; NodeTag tag2; Vec3 pos; NodeTag tagnew;
        SplitSeg(const NodeTag& _tag1, const NodeTag& _tag2, const Vec3& _pos, const NodeTag& _tagnew) :
        tag1(_tag1), tag2(_tag2), pos(_pos), tagnew(_tagnew) {}
        SplitSeg(char* line) {
            int type;
            sscanf(line, "%d %d %d %d %d %lf %lf %lf %d %d",
                   &type, &tag1.domain, &tag1.index, &tag2.domain, &tag2.index,
                   &pos.x, &pos.y, &pos.z, &tagnew.domain, &tagnew.index);
        }
        inline void write(FILE* fp) const {
            fprintf(fp, "%d %d %d %d %d %e %e %e %d %d\n",
                    SPLIT_SEG, tag1.domain, tag1.index, tag2.domain, tag2.index,
                    pos.x, pos.y, pos.z, tagnew.domain, tagnew.index);
        }
    };
    
    struct MergeNodes {
        NodeTag tag1; NodeTag tag2; Vec3 pos;
        MergeNodes(const NodeTag& _tag1, const NodeTag& _tag2, const Vec3& _pos) :
        tag1(_tag1), tag2(_tag2), pos(_pos) {}
        MergeNodes(char* line) {
            int type;
            sscanf(line, "%d %d %d %d %d %lf %lf %lf",
                   &type, &tag1.domain, &tag1.index, &tag2.domain, &tag2.index,
                   &pos.x, &pos.y, &pos.z);
        }
        inline void write(FILE* fp) const {
            fprintf(fp, "%d %d %d %d %d %e %e %e\n",
                    MERGE_NODES, tag1.domain, tag1.index, tag2.domain, tag2.index,
                    pos.x, pos.y, pos.z);
        }
    };
    
    struct SplitMultiNode {
        NodeTag tag; std::vector<NodeTag> tagarms; Vec3 p0; Vec3 p1; NodeTag tagnew;
        SplitMultiNode(const NodeTag& _tag, const std::vector<NodeTag>& _tagarms,
                       const Vec3& _p0, const Vec3& _p1, const NodeTag& _tagnew) :
        tag(_tag), tagarms(_tagarms), p0(_p0), p1(_p1), tagnew(_tagnew) {}
        SplitMultiNode(char* line) {
            int type, size;
            std::istringstream sline(line);
            sline >> type >> tag.domain >> tag.index >> size;
            for (int i = 0; i < size; i++) {
                NodeTag t;
                sline >> t.domain >> t.index;
                tagarms.push_back(t);
            }
            sline >> p0.x >> p0.y >> p0.z >> p1.x >> p1.y >> p1.z >> tagnew.domain >> tagnew.index;
        }
        inline void write(FILE* fp) const {
            fprintf(fp, "%d %d %d %d",
                    SPLIT_MULTI_NODE, tag.domain, tag.index, (int)tagarms.size());
            for (const auto& t : tagarms)
                fprintf(fp, " %d %d", t.domain, t.index);
            fprintf(fp, " %e %e %e %e %e %e %d %d\n",
                    p0.x, p0.y, p0.z, p1.x, p1.y, p1.z, tagnew.domain, tagnew.index);
        }
    };
    
    struct UpdateSegPlane {
        NodeTag tag1; NodeTag tag2; Vec3 plane;
        UpdateSegPlane(const NodeTag& _tag1, const NodeTag& _tag2, const Vec3& _plane) :
        tag1(_tag1), tag2(_tag2), plane(_plane) {}
        UpdateSegPlane(char* line) {
            int type;
            sscanf(line, "%d %d %d %d %d %lf %lf %lf",
                   &type, &tag1.domain, &tag1.index, &tag2.domain, &tag2.index,
                   &plane.x, &plane.y, &plane.z);
        }
        inline void write(FILE* fp) const {
            fprintf(fp, "%d %d %d %d %d %e %e %e\n",
                    UPDATE_SEG_PLANE, tag1.domain, tag1.index, tag2.domain, tag2.index,
                    plane.x, plane.y, plane.z);
        }
    };
    
    struct PurgeNetwork {
        PurgeNetwork() {}
        PurgeNetwork(char* line) {}
        inline void write(FILE* fp) const {
            fprintf(fp, "%d\n",
                    PURGE_NETWORK);
        }
    };
    
    struct UpdateOutput {
        UpdateOutput() {}
        UpdateOutput(char* line) {}
        inline void write(FILE* fp) const {
            fprintf(fp, "%d\n",
                    UPDATE_OUTPUT);
        }
    };
    
    using Operation = std::variant<
        Initialize,
        TimeIntegrate,
        PlasticStrain,
        MoveNode,
        SplitSeg,
        MergeNodes,
        SplitMultiNode,
        UpdateSegPlane,
        PurgeNetwork,
        UpdateOutput
    >;

    std::vector<Operation> ops;
    int iop = -1;
    int filecounter = 0;
    bool record = false;
    
    void activate() { record = true; }
    void deactivate() { record = false; }
    
    template<typename T>
    inline void add_op(const T& op) {
        if (!record) return;
        ops.push_back(op);
    }
    
    void clear() { 
        ops.clear();
        iop = -1;
    }
    
    bool step() {
        return (++iop < ops.size());
    }
    
    Operation* current() {
        return &ops[iop];
    }
    
    Operation* iterate() {
        if (!step()) {
            printf("Error: oprec reached end of op list\n");
            exit(1);
        }
        return current();
    }
    
    void write_file(std::string oprec_file);
    void read_file(std::string oprec_file);
};

/*---------------------------------------------------------------------------
 *
 *    Struct:       NodeMap
 *
 *-------------------------------------------------------------------------*/
struct NodeMap {
    std::map<NodeTag,int> map;
    
    void reset(SerialDisNet* network);
    void add(const NodeTag& tag, int i);
    int find(const NodeTag& tag, bool required=true);
    int find_seg(SerialDisNet* network, const NodeTag& tag1, const NodeTag& tag2);
    int find_arm(SerialDisNet* network, const NodeTag& tag1, const NodeTag& tag2);
    void check_size(SerialDisNet* network, std::string name);
};

/*---------------------------------------------------------------------------
 *
 *    Struct:       OpRecContext
 *                  Context handed to OpRecAnalysis hooks: gives access to
 *                  the system being replayed and to the tag->index map.
 *
 *-------------------------------------------------------------------------*/
struct OpRecContext {
    System* system;
    NodeMap& nodemap;

    // Fetch the serial network lazily: operations such as TimeIntegrate
    // work on the device network, so eagerly calling get_serial_network()
    // for every operation would trigger unnecessary memory transfers.
    SerialDisNet* network() const { return system->get_serial_network(); }
    int find(const NodeTag& tag) const { return nodemap.find(tag); }
};

/*---------------------------------------------------------------------------
 *
 *    Struct:       OpRecResult
 *                  Uniform outcome of an operation passed to after() hooks.
 *
 *-------------------------------------------------------------------------*/
struct OpRecResult {
    bool error = false; // MergeNodes: merge was reverted (network unchanged)
    int inew = -1;      // SplitSeg / SplitMultiNode: index of the new node
};

/*---------------------------------------------------------------------------
 *
 *    Class:        OpRecAnalysis
 *                  Base class for user-defined analyses of the network
 *                  evolution. An analysis is attached to an OpRecPlayer
 *                  and is notified before and after each operation is
 *                  applied by the player. The operation itself is always
 *                  executed by the canonical core code, so an analysis only
 *                  needs to inspect the network state around it, e.g.
 *                  by taking a snapshot in before() and comparing in after().
 *                  Override only the hooks of interest; defaults are no-ops.
 *
 *-------------------------------------------------------------------------*/
#define OPREC_ANALYSIS_HOOKS(T)                                                      \
    virtual void before(const OpRec::T& op, const OpRecContext& ctx) {}              \
    virtual void after(const OpRec::T& op, const OpRecContext& ctx, const OpRecResult& res) {}

class OpRecAnalysis {
public:
    virtual ~OpRecAnalysis() = default;
    OPREC_ANALYSIS_HOOKS(Initialize)
    OPREC_ANALYSIS_HOOKS(TimeIntegrate)
    OPREC_ANALYSIS_HOOKS(PlasticStrain)
    OPREC_ANALYSIS_HOOKS(MoveNode)
    OPREC_ANALYSIS_HOOKS(SplitSeg)
    OPREC_ANALYSIS_HOOKS(MergeNodes)
    OPREC_ANALYSIS_HOOKS(SplitMultiNode)
    OPREC_ANALYSIS_HOOKS(UpdateSegPlane)
    OPREC_ANALYSIS_HOOKS(PurgeNetwork)
    OPREC_ANALYSIS_HOOKS(UpdateOutput)
};

#undef OPREC_ANALYSIS_HOOKS

/*---------------------------------------------------------------------------
 *
 *    Class:        OpRecPlayer
 *
 *-------------------------------------------------------------------------*/
class OpRecPlayer {
public:
    System* system = nullptr;
    NodeMap nodemap;
    std::vector<OpRecAnalysis*> analyses; // non-owning

    OpRecPlayer(System* _system);
    virtual ~OpRecPlayer() = default;

    void add_analysis(OpRecAnalysis* analysis) { analyses.push_back(analysis); }
    void replay(const std::vector<OpRec::Operation>& ops);

    virtual void handle(const OpRec::Initialize& op);
    virtual void handle(const OpRec::TimeIntegrate& op);
    virtual void handle(const OpRec::PlasticStrain& op);
    virtual void handle(const OpRec::MoveNode& op);
    virtual int handle(const OpRec::SplitSeg& op);
    virtual bool handle(const OpRec::MergeNodes& op);
    virtual int handle(const OpRec::SplitMultiNode& op);
    virtual void handle(const OpRec::UpdateSegPlane& op);
    virtual void handle(const OpRec::PurgeNetwork& op);
    virtual void handle(const OpRec::UpdateOutput& op);
    virtual void execute(const OpRec::Operation& op);
};

/*---------------------------------------------------------------------------
 *
 *    Function:     oprec_replay_on_copy()
 *                  Replay a list of operations on a private copy of a
 *                  reference network, notifying the given analyses. The
 *                  copy is discarded afterwards, so the actual simulation
 *                  is left untouched.
 *
 *-------------------------------------------------------------------------*/
void oprec_replay_on_copy(System* system, const SerialDisNet& ref_net,
                          const std::vector<OpRec::Operation>& ops,
                          const std::vector<OpRecAnalysis*>& analyses);

} // namespace ExaDiS

#endif
