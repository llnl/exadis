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

#include "oprec.h"
#include "driver.h"
#include <type_traits>

namespace ExaDiS {

/*---------------------------------------------------------------------------
 *
 *    Method:       OpRec::write_file()
 *
 *-------------------------------------------------------------------------*/
void OpRec::write_file(std::string oprec_file)
{
    if (!record) return;
    
    printf("Writing oprec file\n");
    printf(" Oprec file: %s\n", oprec_file.c_str());
    
    FILE* fp = fopen(oprec_file.c_str(), "a");
    if (fp == NULL)
        ExaDiS_fatal("Error: cannot open oprec file %s\n", oprec_file.c_str());
    
    for (const auto& op : ops)
        std::visit([fp](const auto& concrete_op) { concrete_op.write(fp); }, op);
    
    fclose(fp);
    
    clear();
}

/*---------------------------------------------------------------------------
 *
 *    Method:       OpRec::read_file()
 *
 *-------------------------------------------------------------------------*/
void OpRec::read_file(std::string oprec_file)
{
    clear();
    
    FILE* fp = fopen(oprec_file.c_str(), "r");
    if (fp == NULL)
        ExaDiS_fatal("Error: cannot open oprec file %s\n", oprec_file.c_str());
    
    char* line = NULL;
    size_t len = 0;
    
    while (getline(&line, &len, fp) != -1) {
        int optype;
        sscanf(line, "%d", &optype);

        switch (optype) {
            case INITIALIZE:
                ops.push_back(Initialize(line));
                break;
            case TIME_INTEGRATE:
                ops.push_back(TimeIntegrate(line));
                break;
            case PLASTIC_STRAIN:
                ops.push_back(PlasticStrain(line));
                break;
            case MOVE_NODE:
                ops.push_back(MoveNode(line));
                break;
            case SPLIT_SEG:
                ops.push_back(SplitSeg(line));
                break;
            case MERGE_NODES:
                ops.push_back(MergeNodes(line));
                break;
            case SPLIT_MULTI_NODE:
                ops.push_back(SplitMultiNode(line));
                break;
            case UPDATE_SEG_PLANE:
                ops.push_back(UpdateSegPlane(line));
                break;
            case PURGE_NETWORK:
                ops.push_back(PurgeNetwork(line));
                break;
            case UPDATE_OUTPUT:
                ops.push_back(UpdateOutput(line));
                break;
            default:
                break;
        }
    }
    
    fclose(fp);
}

/*---------------------------------------------------------------------------
 *
 *    Struct:       NodeMap
 *                  Struct to track and retrieve nodes by their tag
 *
 *-------------------------------------------------------------------------*/
void NodeMap::reset(SerialDisNet* network) {
    map.clear();
    for (size_t i = 0; i < network->nodes.size(); i++)
        map.emplace(network->nodes[i].tag, i);
}

void NodeMap::add(const NodeTag& tag, int i) {
    if (find(tag, false) != -1)
        ExaDiS_fatal("Error: node with tag = (%d,%d) already exists\n", tag.domain, tag.index);
    map.emplace(tag, i);
}

int NodeMap::find(const NodeTag& tag, bool required) {
    auto iter = map.find(tag);
    if (iter == map.end()) {
        if (required)
            ExaDiS_fatal("Error: cannot find node with tag = (%d,%d)\n", tag.domain, tag.index);
        return -1;
    } else {
        return iter->second;
    }
}

int NodeMap::find_seg(SerialDisNet* network, const NodeTag& tag1, const NodeTag& tag2) {
    int n1 = find(tag1);
    int s = -1;
    for (int i = 0; i < network->conn[n1].num; i++) {
        if (network->nodes[network->conn[n1].node[i]].tag == tag2) {
            s = network->conn[n1].seg[i]; break;
        }
    }
    if (s < 0)
        ExaDiS_fatal("Error: cannot find segment with tag = (%d,%d)-(%d,%d)\n",
        tag1.domain, tag1.index, tag2.domain, tag2.index);
    return s;
}

int NodeMap::find_arm(SerialDisNet* network, const NodeTag& tag1, const NodeTag& tag2) {
    int n1 = find(tag1);
    int c = -1;
    for (int i = 0; i < network->conn[n1].num; i++) {
        if (network->nodes[network->conn[n1].node[i]].tag == tag2) {
            c = i; break;
        }
    }
    if (c < 0)
        ExaDiS_fatal("Error: cannot find arm with tag = (%d,%d)-(%d,%d)\n",
        tag1.domain, tag1.index, tag2.domain, tag2.index);
    return c;
}

void NodeMap::check_size(SerialDisNet* network, std::string name) {
    if (map.size() != network->nodes.size())
        ExaDiS_fatal("Error: inconsistent node sizes %lu - %lu after %s\n",
        map.size(), network->nodes.size(), name.c_str());
}

/*---------------------------------------------------------------------------
 *
 *    Class:        OpRecPlayer
 *                  Methods to replay a simulation from oprec files
 *
 *-------------------------------------------------------------------------*/
OpRecPlayer::OpRecPlayer(System* _system) : system(_system) {
    nodemap.reset(system->get_serial_network());
}

void OpRecPlayer::handle(const OpRec::Initialize& op)
{
    // Initialize operation
    // Check version
    if (op.version != std::atof(OPREC_VERSION))
        ExaDiS_fatal("Error: oprec file version %g is not compatible with oprec version = %g\n",
        op.version, OPREC_VERSION);
    /*
    // Check communication type and layout
    if (op.commname != std::string(system->comm->name()) ||
        (system->comm->ndom - op.ndom).norm2() > 0)
        ExaDiS_fatal("Error: cannot replay with a different communication layout (%s: %d x %d x %d)\n",
        op.commname.c_str(), op.ndom.x, op.ndom.y, op.ndom.z);
    */
}

void OpRecPlayer::handle(const OpRec::TimeIntegrate& op)
{
    // Time-integration operation
    system->realdt = op.dt;

    if (op.rec_pos) {
        DeviceDisNet* net = system->get_device_network();
        Kokkos::resize(system->xold, net->Nnodes_local);
        System* s = system;
        auto nodes = net->get_nodes();
        Kokkos::parallel_for(net->Nnodes_local, KOKKOS_LAMBDA(const int i) {
            s->xold(i) = nodes[i].pos;
        });
        Kokkos::fence();
    }
}

void OpRecPlayer::handle(const OpRec::PlasticStrain& op)
{
    // Plastic strain operation
    system->density = op.density;
    system->dEp = op.dEp;
    system->dWp = op.dWp;
}

void OpRecPlayer::handle(const OpRec::MoveNode& op)
{
    // Move node operation
    int i = nodemap.find(op.tag);
    Vec3 pos = op.pos;

    SerialDisNet* network = system->get_serial_network();
    network->move_node(i, pos, system->dEp);
}

int OpRecPlayer::handle(const OpRec::SplitSeg& op)
{
    // Split segment operation
    SerialDisNet* network = system->get_serial_network();
    int s = nodemap.find_seg(network, op.tag1, op.tag2);
    Vec3 pos = op.pos;
    int nnew = network->split_seg(s, pos);

    NodeTag tagnew = network->nodes[nnew].tag;
    if (!(tagnew == op.tagnew))
        ExaDiS_fatal("Error: inconsistent new node tag after SplitSeg\n");
    nodemap.add(tagnew, nnew);
    nodemap.check_size(network,"SPLIT_SEG");

    return nnew;
}

bool OpRecPlayer::handle(const OpRec::MergeNodes& op)
{
    // Merge nodes operation
    int n1 = nodemap.find(op.tag1);
    int n2 = nodemap.find(op.tag2);
    Vec3 pos = op.pos;

    SerialDisNet* network = system->get_serial_network();
    bool error = network->merge_nodes_position(n1, n2, pos, system->dEp);
    if (!error && system->crystal.use_glide_planes)
        system->crystal.reset_node_glide_planes(network, n1);
    nodemap.check_size(network,"MERGE_NODES");

    return error;
}

int OpRecPlayer::handle(const OpRec::SplitMultiNode& op)
{
    // Split multi node operation
    int i = nodemap.find(op.tag);
    Vec3 p0 = op.p0;
    Vec3 p1 = op.p1;

    SerialDisNet* network = system->get_serial_network();
    std::vector<int> arms;
    for (const auto& t : op.tagarms) {
        int c = nodemap.find_arm(network, op.tag, t);
        arms.push_back(c);
    }
    int inew = Topology::execute_split(system, network, i, arms, p0, p1);

    NodeTag tagnew = network->nodes[inew].tag;
    if (!(tagnew == op.tagnew))
        ExaDiS_fatal("Error: inconsistent new node tag after SplitMultiNode\n");
    nodemap.add(tagnew, inew);
    nodemap.check_size(network,"SPLIT_MULTI_NODE");

    return inew;
}

void OpRecPlayer::handle(const OpRec::UpdateSegPlane& op)
{
    // Update segment plane operation
    SerialDisNet* network = system->get_serial_network();
    int s = nodemap.find_seg(network, op.tag1, op.tag2);
    network->segs[s].plane = op.plane;
}

void OpRecPlayer::handle(const OpRec::PurgeNetwork& op)
{
    // Purge network operation
    SerialDisNet* network = system->get_serial_network();
    network->purge_network();
    nodemap.reset(network);
    nodemap.check_size(network,"PURGE_NETWORK");
}

void OpRecPlayer::handle(const OpRec::UpdateOutput& op) {}

void OpRecPlayer::execute(const OpRec::Operation& op)
{
    if (analyses.empty()) {
        std::visit([this](const auto& concrete_op) { handle(concrete_op); }, op);
        return;
    }

    std::visit([this](const auto& concrete_op) {
        OpRecContext ctx{system, nodemap};
        for (auto* analysis : analyses) analysis->before(concrete_op, ctx);

        OpRecResult res;
        using R = decltype(handle(concrete_op));
        if constexpr (std::is_void_v<R>) handle(concrete_op);
        else if constexpr (std::is_same_v<R, bool>) res.error = handle(concrete_op);
        else res.inew = handle(concrete_op);

        for (auto* analysis : analyses) analysis->after(concrete_op, ctx, res);
    }, op);
}

void OpRecPlayer::replay(const std::vector<OpRec::Operation>& ops)
{
    for (const OpRec::Operation& op : ops)
        execute(op);
}

/*---------------------------------------------------------------------------
 *
 *    Function:     oprec_replay_on_copy()
 *
 *-------------------------------------------------------------------------*/
void oprec_replay_on_copy(System* system, const SerialDisNet& ref_net,
                          const std::vector<OpRec::Operation>& ops,
                          const std::vector<OpRecAnalysis*>& analyses)
{
    SerialDisNet* net = new SerialDisNet(ref_net);
    System* shadow_net = make_system(net, system->crystal, system->params);
    shadow_net->oprec->deactivate();
    {
        OpRecPlayer player(shadow_net);
        player.analyses = analyses;
        player.replay(ops);
    }
    exadis_delete(shadow_net); // net freed upon delete
}

/*---------------------------------------------------------------------------
 *
 *    Method:       ExaDiSApp::oprec_save_integration()
 *
 *-------------------------------------------------------------------------*/
void ExaDiSApp::oprec_save_integration(Control& ctrl)
{
    if (!system->oprec) return;
    if (!system->oprec->record) return;
    
    bool rec_pos = (ctrl.oprecposfreq > 0) ? (istep % ctrl.oprecposfreq == 0) : false;
    
    // Start time step
    system->oprec->add_op(OpRec::TimeIntegrate(rec_pos, system->realdt));
    
    if (rec_pos) {
        // Save new node positions
        DeviceDisNet* net = system->get_device_network();
        auto h_nodes = Kokkos::create_mirror_view(net->nodes);
        Kokkos::deep_copy(h_nodes, net->nodes);
        for (int i = 0; i < net->Nnodes_local; i++)
            system->oprec->add_op(OpRec::MoveNode(h_nodes(i).tag, h_nodes(i).pos));
    }
}

/*---------------------------------------------------------------------------
 *
 *    Function:     ExaDiSApp::oprec_replay()
 *                  Function to replay a simulation from OpRec files.
 *
 *-------------------------------------------------------------------------*/
void ExaDiSApp::oprec_replay(Control& ctrl, std::string oprec_file)
{
    ExaDiS_log("ExaDiS OpRec replay mode\n");
    
    // Iniatialize and check that everything is setup properly
    initialize(ctrl, false);
    
    OpRec* oprec = system->oprec;
    oprec->deactivate();
    
    OpRecPlayer oprec_player(system);
    
    timer.reset();
    
    int num_files = 0;
    bool read_files = true;
    while (read_files) {
    
        std::string file;
        if (oprec_file.find("*") == std::string::npos) {
            file = oprec_file;
            read_files = false;
        } else {
            file = replace_string(oprec_file, "*", std::to_string(num_files));
        }
        
        FILE* fp = fopen(file.c_str(), "r");
        if (fp == NULL) {
            if (num_files == 0) {
                ExaDiS_fatal("Error: cannot open data file %s\n", file.c_str());
            } else {
                break;
            }
        }
        fclose(fp);
        
        ExaDiS_log("Reading oprec file %s\n", file.c_str());
        oprec->read_file(file);
        num_files++;
    
        // Main loop
        while (oprec->step()) {
        
            OpRec::Operation* op = oprec->current();

            // System level updates
            oprec_player.execute(*op);
            
            // Driver level updates
            if (std::holds_alternative<OpRec::UpdateOutput>(*op))
            {
                // Stepping
                istep++;
                // Update stress
                update_mechanics(ctrl);
                // Output
                output(ctrl);
            }
            
        } // end loop over op
    
    } // end loop over files
    
    Kokkos::fence();
    double totaltime = timer.seconds();
    system->print_timers(totaltime);
    ExaDiS_log("REPLAY TIME: %f sec\n", totaltime);
}

} // namespace ExaDiS
