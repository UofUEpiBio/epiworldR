#ifndef EPIWORLD_MODEL_MEAT_HPP
#define EPIWORLD_MODEL_MEAT_HPP

#include <vector>
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <functional>
#include <memory>
#include <random>
#include <string>
#include <map>
#include <unordered_map>
#include "config.hpp"
#include "userdata-bones.hpp"
#include "adjlist-bones.hpp"
#include "model-bones.hpp"
#include "virus-bones.hpp"
#include "agent-bones.hpp"
#include "tool-bones.hpp"
#include "rng-utils.hpp"
#include "modeldiagram-bones.hpp"

/**
 * @brief Function factory for saving model runs
 *
 * @details This function is the default behavior of the `run_multiple`
 * member of `Model`. By default only the total history (
 * case counts by unit of time.)
 *
 * @param fmt
 * @param total_hist
 * @param virus_info
 * @param virus_hist
 * @param tool_info
 * @param tool_hist
 * @param transmission
 * @param transition
 * @return std::function<void(size_t,Model*)>
 */
inline std::function<void(size_t,Model*)> make_save_run(
    std::string fmt,
    bool total_hist,
    bool virus_info,
    bool virus_hist,
    bool tool_info,
    bool tool_hist,
    bool transmission,
    bool transition,
    bool reproductive,
    bool generation,
    bool active_cases,
    bool outbreak_size,
    bool hospitalizations
    )
{

    // Counting number of %
    int n_fmt = 0;
    for (auto & f : fmt)
        if (f == '%')
            n_fmt++;

    if (n_fmt != 1)
        throw std::logic_error("The -fmt- argument must have only one \"%\" symbol.");

    // Outputs to save, in the order of the arguments (as run_output_names())
    const std::vector< bool > what_to_save = {
        virus_info, virus_hist, tool_info, tool_hist, total_hist,
        transmission, transition, reproductive, generation, active_cases,
        outbreak_size, hospitalizations
    };

    std::vector< std::string > whats;
    for (size_t i = 0u; i < what_to_save.size(); ++i)
        if (what_to_save[i])
            whats.push_back(run_output_names()[i]);

    std::function<void(size_t,Model*)> saver = [fmt,whats](
        size_t niter, Model * m
    ) -> void {

        auto out = m->get_db().get_run_outputs(whats);

        for (const auto & what : whats)
        {
            char buff[1024u];
            snprintf(buff, sizeof(buff), (fmt + "_" + what + ".csv").c_str(), niter);
            write_table(buff, out.at(what));
        }

    };

    return saver;
}


inline void Model::_add_event(
    Agent * agent_,
    VirusPtr virus_,
    ToolPtr tool_,
    epiworld_fast_int new_state_,
    epiworld_fast_int queue_,
    EventAction action_,
    int layer_
) {

    ++nactions;

    #ifdef EPI_DEBUG
    if (nactions == 0)
        throw std::logic_error("Events cannot be zero!!");
    #endif

    if (nactions > events.size())
    {

        events.emplace_back(
            Event(
                agent_, virus_, tool_, new_state_, queue_, action_,
                layer_
            ));
        events.back().transition = nh_pending;
        events.back().track = nh_pending_track;

    }
    else
    {

        Event & A = events.at(nactions - 1u);

        A.agent      = std::move(agent_);
        A.virus      = std::move(virus_);
        A.tool       = std::move(tool_);
        A.new_state  = std::move(new_state_);
        A.queue      = std::move(queue_);
        A.action     = std::move(action_);
        A.layer      = layer_;
        A.transition = nh_pending;
        A.track      = nh_pending_track;

    }

    return;

}

inline void Model::state_index_build()
{

    const size_t ns = static_cast< size_t >(nstates);
    const size_t n  = population.size();

    // Counting sort of the agents by state
    state_start.assign(ns + 1u, 0u);
    for (auto & p : population)
        state_start[p.state + 1u]++;

    for (size_t s = 0u; s < ns; ++s)
        state_start[s + 1u] += state_start[s];

    state_order.resize(n);
    state_member_pos.resize(n);
    agent_state.resize(n);
    agent_carrier.assign(n, 0);
    state_degree.assign(ns, 0u);
    state_carriers.assign(ns, 0u);
    state_carrier_degree.assign(ns, 0u);

    std::vector< size_t > next(state_start.begin(), state_start.end() - 1);
    for (auto & p : population)
    {

        const size_t id = static_cast< size_t >(p.id);
        const size_t pos = next[p.state]++;
        state_order[pos] = id;
        state_member_pos[id] = pos;
        agent_state[id] = p.state;

        const size_t deg = network_degree(id);
        state_degree[p.state] += deg;
        if (p.virus != nullptr)
        {
            agent_carrier[id] = 1;
            state_carriers[p.state]++;
            state_carrier_degree[p.state] += deg;
        }

    }

    state_index_ready = true;

    // The push scratch space is sized (and cleared) on first use; a step that
    // was interrupted by an exception must not leave marks for the next run.
    push_slot.clear();
    push_visit.clear();
    push_sources.clear();
    push_targets.clear();

}

inline void Model::state_index_move(
    size_t id,
    unsigned int state_old,
    unsigned int state_new
)
{

    // Swaps the entries at positions `a` and `b` of state_order
    auto swap_pos = [this](size_t a, size_t b) -> void {
        size_t ida = state_order[a];
        size_t idb = state_order[b];
        state_order[a] = idb;
        state_order[b] = ida;
        state_member_pos[idb] = a;
        state_member_pos[ida] = b;
    };

    size_t pos = state_member_pos[id];

    if (state_old < state_new)
    {

        // Move to the end of each block and shift that block's end down, so
        // the agent becomes the first of the next block.
        for (unsigned int s = state_old; s < state_new; ++s)
        {
            size_t last = state_start[s + 1u] - 1u;
            swap_pos(pos, last);
            state_start[s + 1u]--;
            pos = last;
        }

    }
    else
    {

        // Mirror: move to the front of the block and shift its start up, so
        // the agent becomes the last of the previous block.
        for (unsigned int s = state_old; s > state_new; --s)
        {
            size_t first = state_start[s];
            swap_pos(pos, first);
            state_start[s]++;
            pos = first;
        }

    }

    agent_state[id] = state_new;

}

inline AgentIdsView Model::state_index_members(size_t state) const
{
    const size_t from = state_start[state];
    return AgentIdsView(
        state_order.data() + from, state_start[state + 1u] - from
    );
}

inline void Model::state_index_update(
    Agent * p,
    unsigned int state_old,
    bool had_virus
)
{

    const unsigned int state_new = p->state;
    const bool has_virus = (p->virus != nullptr);

    if ((state_new == state_old) && (has_virus == had_virus))
        return;

    const size_t id  = static_cast< size_t >(p->id);
    const size_t deg = network_degree(id);

    if (state_new != state_old)
    {

        state_index_move(id, state_old, state_new);

        state_degree[state_old] -= deg;
        state_degree[state_new] += deg;

    }

    if (has_virus != had_virus)
        agent_carrier[id] = has_virus ? 1 : 0;

    if (had_virus)
    {
        state_carriers[state_old]--;
        state_carrier_degree[state_old] -= deg;
    }

    if (has_virus)
    {
        state_carriers[state_new]++;
        state_carrier_degree[state_new] += deg;
    }

}

inline void Model::state_index_degree(size_t id, int delta)
{

    if (!state_index_ready || (delta == 0))
        return;

    // Unsigned arithmetic wraps, so adding a "negative" delta is exact
    const auto & p = population[id];
    const size_t d = static_cast< size_t >(static_cast< std::ptrdiff_t >(delta));
    state_degree[p.state] += d;
    if (p.virus != nullptr)
        state_carrier_degree[p.state] += d;

}

inline AgentIdsView Model::get_agents_in_state(
    epiworld_fast_uint state
) const
{

    if (!state_index_ready)
        throw std::logic_error(
            "The agents-by-state index is built when the model runs. Call "
            "run() (or run_multiple()) before get_agents_in_state()."
        );

    if (state >= nstates)
        throw std::range_error(
            "The state " + std::to_string(state) + " is out of range. " +
            "The model currently has " + std::to_string(nstates) + " states."
        );

    return state_index_members(state);

}

inline void Model::events_run()
{
    // Making the call
    size_t nevents_tmp = 0;
    while (nevents_tmp < nactions)
    {

        Event & a = events[nevents_tmp++];

        // A declared transition applies only if the agent is still in one of
        // its sources (it may have moved earlier in the same pass). Its event
        // carries the target stage (of its track) or status, made a cell here.
        const int transition = a.transition;
        const int ev_track = a.track;
        if (!tracks.empty() && (transition != -1))
        {

            Agent * q = a.agent;
            const unsigned int c = q->state;
            const int k = nh_status_of(c);

            if (nh_is_status_tr(transition))
            {

                if (!st->is_source(nh_status_tr(transition), k))
                    continue;

                bool removed = false;
                for (const auto & t : tracks)
                    removed = removed || t.removed(nh_stage_of(t, c));
                if (removed)
                    continue;

                a.new_state = static_cast< epiworld_fast_int >(
                    nh_with_status(c, static_cast< int >(a.new_state))
                );

            }
            else
            {

                const Track & t = tracks[static_cast< size_t >(ev_track)];
                const int s = nh_stage_of(t, c);
                const int to = static_cast< int >(a.new_state);
                if ((transition >= 0) && !t.nh->is_source(transition, s))
                    continue;

                // One infection at a time: an infection finding the agent
                // infected, or a move into a carrier stage of another
                // disease, is stale
                if (
                    q->virus &&
                    (
                        (a.action == EventAction::AddVirus) ||
                        ((q->virus->disease != t.id) && t.nh->is_carrier(to))
                    )
                )
                    continue;

                unsigned int c_new = nh_with_stage(c, t, to);

                // A removal takes the agent out of the other diseases too
                // ("Removed (other disease)"), with the virus of another
                if ((tracks.size() > 1u) && t.removed(to))
                {
                    for (const auto & e : tracks)
                    {
                        const int se = nh_stage_of(e, c_new);
                        if ((e.id != t.id) && (se != e.removed_other) && !e.removed(se))
                            c_new = nh_with_stage(c_new, e, e.removed_other);
                    }

                    if (
                        q->virus && (q->virus->disease != t.id) &&
                        (a.action == EventAction::ChangeState)
                    )
                    {
                        a.action = EventAction::RemoveVirus;
                        a.virus = q->virus;
                    }
                }

                a.new_state = static_cast< epiworld_fast_int >(c_new);

            }

            // The status it had at the start of the day
            if (st && (a.agent->state_last_changed != today()))
                nh_status_sod[static_cast< size_t >(a.agent->id)] = k;

        }

        // Everything read from the event after the handler runs is copied
        // first: a handler can schedule more events (e.g., a virus's
        // post-recovery hook adding a tool), which may grow `events` and leave
        // `a` dangling.
        Agent * p = a.agent;
        const epiworld_fast_int new_state = a.new_state;
        const epiworld_fast_int queue_change = a.queue;
        const unsigned int state_old = p->state;
        const bool had_virus = (p->virus != nullptr);
        const int virus_old = had_virus ? p->virus->get_id() : -1;

        #ifdef EPI_DEBUG
        if (new_state >= static_cast<epiworld_fast_int>(nstates))
        {
            throw std::range_error(
                "The proposed state " + std::to_string(new_state) + " is out of range. " +
                "The model currently has " + std::to_string(nstates - 1) + " states.");

        }
        else if ((new_state != -99) && (new_state < 0))
        {
            throw std::range_error(
                "The proposed state " + std::to_string(new_state) + " is out of range. " +
                "The state cannot be negative.");
        }
        #endif

        // Undoing the change in the transition matrix
        if (
            (new_state != -99) &&
            (p->state_last_changed == today()) &&
            (static_cast<int>(p->state) != new_state)
        )
        {
            // Undoing state change in the transition matrix
            // The previous state is already recorded
            db.update_state(p->state_prev, p->state, true);

        } else if (p->state_last_changed != today())
            p->state_prev = p->state; // Recording the previous state

        switch (a.action)
        {
        case EventAction::AddVirus:
            _event_add_virus(a);
            break;
        case EventAction::AddTool:
            _event_add_tool(a);
            break;
        case EventAction::RemoveVirus:
            _event_rm_virus(a);
            break;
        case EventAction::RemoveTool:
            _event_rm_tool(a);
            break;
        case EventAction::ChangeState:
            _event_change_state(a);
            break;
        default:
            throw std::logic_error("The requested event action is not supported.");
        }

        if (new_state != -99)
            p->state = new_state;

        // Registering that the last change was today
        p->state_last_changed = today();

        if (state_index_ready)
            state_index_update(p, state_old, had_virus);

        // The natural history's bookkeeping: entry days, the stage's duration,
        // the transition counts, and the queue (derived from the stages)
        if (!tracks.empty())
        {

            // Entering a stage, in each disease where the agent moved: entry
            // days, the stage's duration, episodes
            int s_old_ev = 0;
            if (tracks.size() == 1u)
            {
                // One disease: its stage
                s_old_ev = nh_stage_of(state_old);
                if (
                    (nh_stage_of(p->state) != s_old_ev) ||
                    (transition == NH_SEED) || (transition == NH_INITIAL)
                )
                    nh_enter(
                        tracks[0u], *p, static_cast< unsigned int >(s_old_ev),
                        transition
                    );
            }
            else for (auto & t : tracks)
            {
                const int s_old = nh_stage_of(t, state_old);
                const bool own = (t.id == ev_track);
                if (own)
                    s_old_ev = s_old;
                if (
                    (nh_stage_of(t, p->state) != s_old) ||
                    (own && ((transition == NH_SEED) || (transition == NH_INITIAL)))
                )
                    nh_enter(
                        t, *p, static_cast< unsigned int >(s_old),
                        own ? transition : -1
                    );
            }

            // Entering a status: its day, and its duration (which may count
            // from a stage's entry)
            if (st && (nh_status_of(p->state) != nh_status_of(state_old)))
            {

                const size_t id = static_cast< size_t >(p->id);
                const int k = nh_status_of(p->state);
                const int after = st->stages[static_cast< size_t >(k)].after;
                if (after >= 0)
                {
                    const auto & d = st->transitions[after].duration;
                    int base = today();
                    if (d.get_anchor() >= 0)
                    {
                        const int e = get_stage_entered(
                            id, d.get_anchor(), nh_st_anchor[static_cast< size_t >(after)]
                        );
                        if (e >= 0)
                            base = e;
                    }
                    nh_status_until[id] = base + d.draw(*p, *this);
                }
                else
                    nh_status_until[id] = INT_MAX;

            }

            // Counted, if a declared transition did it (by variant: the one
            // the agent carries, caught, or just released)
            if ((transition != -1) && (transition != NH_SEED) &&
                (transition != NH_INITIAL) && (p->state != state_old))
                db.record_declared_transition(
                    ev_track, transition,
                    (p->virus != nullptr) ? p->virus->get_id() : virus_old
                );

            if (use_queuing && (p->state != state_old))
                nh_queue_move(*p, state_old);

            // Reactions (they may schedule more events, applied in this pass)
            if (p->state != state_old)
                nh_react(*p, transition, ev_track, s_old_ev);

            continue;

        }


        #ifdef EPI_DEBUG
        if (static_cast<int>(p->state) >= static_cast<int>(nstates))
                throw std::range_error(
                    "The new state " + std::to_string(p->state) + " is out of range. " +
                    "The model currently has " + std::to_string(nstates - 1) + " states.");
        #endif

        // Updating queue
        if (use_queuing && queue_change != -99)
        {

            if (queue_change == Queue::Everyone)
                queue += p;
            else if (queue_change == -Queue::Everyone)
                queue -= p;
            else if (queue_change == Queue::OnlySelf)
                queue.shift(static_cast< size_t >(p->get_id()), 1);
            else if (queue_change == -Queue::OnlySelf)
                queue.shift(static_cast< size_t >(p->get_id()), -1);
            else if (queue_change != Queue::NoOne)
                throw std::logic_error(
                    "The proposed queue change is not valid. Queue values can be {-2, -1, 0, 1, 2}."
                    );

        }

    }

    // Go back to square 1
    nactions = 0u;

    return;

}

/**
 * @name Default function for combining susceptibility_reduction levels
 *
 * @param pt
 * @return epiworld_double
 */
///@{
inline epiworld_double Model::susceptibility_reduction_mixer(
    Agent* p,
    VirusPtr & v,
    int layer
)
{
    epiworld_double total = 1.0;
    for (auto & tool : p->get_tools())
    {
        if (!tool->targets(*v) || !tool->acts_in(layer))
            continue;

        total *= (1.0 - tool->get_susceptibility_reduction(v, this));
    }

    return 1.0 - total;

}

inline epiworld_double Model::transmission_reduction_mixer(
    Agent* p,
    VirusPtr & v,
    int layer
)
{
    epiworld_double total = 1.0;
    for (auto & tool : p->get_tools())
    {
        if (!tool->targets(*v) || !tool->acts_in(layer))
            continue;

        total *= (1.0 - tool->get_transmission_reduction(v, this));
    }

    return (1.0 - total);

}

inline epiworld_double Model::recovery_enhancer_mixer(
    Agent* p,
    VirusPtr & v
)
{
    epiworld_double total = 1.0;
    for (auto & tool : p->get_tools())
    {
        if (!tool->targets(*v))
            continue;

        total *= (1.0 - tool->get_recovery_enhancer(v, this));
    }

    return 1.0 - total;

}

inline epiworld_double Model::death_reduction_mixer(
    Agent* p,
    VirusPtr & v
) {

    epiworld_double total = 1.0;
    for (auto & tool : p->get_tools())
    {
        if (!tool->targets(*v))
            continue;

        total *= (1.0 - tool->get_death_reduction(v, this));
    }

    return 1.0 - total;

}
///@}

inline std::unique_ptr<Model> Model::clone_ptr()
{
    // Everything is copied
    auto ptr = std::make_unique<Model>(*this);

    #ifdef EPI_DEBUG
    if (*this != *ptr)
        throw std::logic_error("Model::clone_ptr The copies of the model don't match.");
    #endif

    return ptr;
}

inline Model::Model()
{
    db.model = this;
    db.user_data = this;
    if (use_queuing)
        queue.model = this;
}

inline Model::Model(size_t n) : Model()
{
    set_population_size(n);
}

inline Model::Model(const Model & model) :
    name(model.name),
    db(model.db),
    population(model.population),
    viruses(),
    tools(),
    virus_assign(model.virus_assign),
    tool_assign(model.tool_assign),
    param_values(model.param_values),
    param_index(model.param_index),
    param_layout_id(model.param_layout_id),
    param_cycles(model.param_cycles),
    ndays(model.ndays),
    pb(model.pb),
    state_fun(model.state_fun),
    states_labels(model.states_labels),
    nstates(model.nstates),
    verbose(model.verbose),
    current_date(model.current_date),
    globalevents(),
    queue(model.queue),
    use_queuing(model.use_queuing),
    sim_id(model.sim_id),
    post_sampling_fun(model.post_sampling_fun),
    post_sampling_on(model.post_sampling_on),
    state_order(model.state_order),
    state_start(model.state_start),
    state_member_pos(model.state_member_pos),
    agent_state(model.agent_state),
    agent_carrier(model.agent_carrier),
    state_degree(model.state_degree),
    state_carriers(model.state_carriers),
    state_carrier_degree(model.state_carrier_degree),
    state_index_ready(model.state_index_ready),
    infectious_states(model.infectious_states),
    excluded_states(model.excluded_states),
    state_not_infectious(model.state_not_infectious),
    state_excluded(model.state_excluded),
    transmission_mode(model.transmission_mode),
    transmission_mode_last(model.transmission_mode_last),
    transmission_kappa(model.transmission_kappa),
    tracks(model.tracks),
    nh_queue(model.nh_queue),
    st(model.st),
    nh_status_until(model.nh_status_until),
    nh_status_sod(model.nh_status_sod),
    nh_reactions(model.nh_reactions),
    nh_st_when(model.nh_st_when),
    nh_st_anchor(model.nh_st_anchor)
{

    // Pointing to the right place. This needs
    // to be done afterwards since the state zero is set as a function
    // of the population.
    db.model = this;
    db.user_data.model = this;

    if (use_queuing)
        queue.model = this;

    agents_data = model.agents_data;
    agents_data_ncols = model.agents_data_ncols;

    rbinomd = model.rbinomd;
    rbinomd_n = model.rbinomd_n;
    rbinomd_fast_lambda = model.rbinomd_fast_lambda;
    rbinomd_use_poisson = model.rbinomd_use_poisson;

    // Deep-copy model-level objects so clones can run independently in parallel.
    viruses.reserve(model.viruses.size());
    for (const auto & v : model.viruses)
        viruses.emplace_back(std::shared_ptr<Virus>(v->clone_ptr()));

    tools.reserve(model.tools.size());
    for (const auto & t : model.tools)
        tools.emplace_back(std::shared_ptr<Tool>(t->clone_ptr()));

    globalevents.reserve(model.globalevents.size());
    for (const auto & ge : model.globalevents)
        globalevents.emplace_back(std::shared_ptr<GlobalEvent>(ge->clone_ptr()));

    layers.reserve(model.layers.size());
    for (const auto & layer : model.layers)
        layers.emplace_back(layer->clone());

    layers_attach();

    // A copy is not in a run, even if the source is
    set_running(running);

}

inline Model::Model(Model && model) :
    name(std::move(model.name)),
    db(std::move(model.db)),
    population(std::move(model.population)),
    agents_data(std::move(model.agents_data)),
    agents_data_ncols(std::move(model.agents_data_ncols)),
    // Virus
    viruses(std::move(model.viruses)),
    // Tools
    tools(std::move(model.tools)),
    virus_assign(std::move(model.virus_assign)),
    tool_assign(std::move(model.tool_assign)),
    // Pseudo-RNG
    engine(std::move(model.engine)),
    runifd_a(model.runifd_a),
    runifd_b(model.runifd_b),
    rnormd(std::move(model.rnormd)),
    rgammad(std::move(model.rgammad)),
    rlognormald(std::move(model.rlognormald)),
    rexpd(std::move(model.rexpd)),
    rbinomd(std::move(model.rbinomd)),
    rbinomd_n(model.rbinomd_n),
    rbinomd_fast_lambda(model.rbinomd_fast_lambda),
    rbinomd_use_poisson(model.rbinomd_use_poisson),
    param_values(std::move(model.param_values)),
    param_index(std::move(model.param_index)),
    param_layout_id(model.param_layout_id),
    param_cycles(std::move(model.param_cycles)),
    // Others
    ndays(model.ndays),
    pb(std::move(model.pb)),
    state_fun(std::move(model.state_fun)),
    states_labels(std::move(model.states_labels)),
    nstates(model.nstates),
    verbose(model.verbose),
    current_date(std::move(model.current_date)),
    globalevents(std::move(model.globalevents)),
    layers(std::move(model.layers)),
    queue(std::move(model.queue)),
    use_queuing(model.use_queuing),
    sim_id(model.sim_id),
    post_sampling_fun(std::move(model.post_sampling_fun)),
    post_sampling_on(model.post_sampling_on),
    state_order(std::move(model.state_order)),
    state_start(std::move(model.state_start)),
    state_member_pos(std::move(model.state_member_pos)),
    agent_state(std::move(model.agent_state)),
    agent_carrier(std::move(model.agent_carrier)),
    state_degree(std::move(model.state_degree)),
    state_carriers(std::move(model.state_carriers)),
    state_carrier_degree(std::move(model.state_carrier_degree)),
    state_index_ready(model.state_index_ready),
    infectious_states(std::move(model.infectious_states)),
    excluded_states(std::move(model.excluded_states)),
    state_not_infectious(std::move(model.state_not_infectious)),
    state_excluded(std::move(model.state_excluded)),
    transmission_mode(model.transmission_mode),
    transmission_mode_last(model.transmission_mode_last),
    transmission_kappa(model.transmission_kappa),
    tracks(std::move(model.tracks)),
    nh_queue(std::move(model.nh_queue)),
    st(std::move(model.st)),
    nh_status_until(std::move(model.nh_status_until)),
    nh_status_sod(std::move(model.nh_status_sod)),
    nh_reactions(std::move(model.nh_reactions)),
    nh_st_when(std::move(model.nh_st_when)),
    nh_st_anchor(std::move(model.nh_st_anchor))
{

    db.model = this;
    db.user_data.model = this;

    if (use_queuing)
        queue.model = this;

    layers_attach();

}

inline Model & Model::operator=(const Model & m)
{
    if (this == &m)
        return *this;

    name = m.name;

    population = m.population;

    db = m.db;
    db.model = this;
    db.user_data.model = this;

    viruses.clear();
    viruses.reserve(m.viruses.size());
    for (const auto & v : m.viruses)
        viruses.emplace_back(std::shared_ptr<Virus>(v->clone_ptr()));

    tools.clear();
    tools.reserve(m.tools.size());
    for (const auto & t : m.tools)
        tools.emplace_back(std::shared_ptr<Tool>(t->clone_ptr()));

    virus_assign = m.virus_assign;
    tool_assign = m.tool_assign;

    param_values    = m.param_values;
    param_index     = m.param_index;
    param_layout_id = m.param_layout_id;
    param_cycles    = m.param_cycles;
    ndays      = m.ndays;
    pb         = m.pb;

    state_fun    = m.state_fun;
    states_labels = m.states_labels;
    nstates       = m.nstates;

    verbose     = m.verbose;

    current_date = m.current_date;

    globalevents.clear();
    globalevents.reserve(m.globalevents.size());
    for (const auto & ge : m.globalevents)
        globalevents.emplace_back(std::shared_ptr<GlobalEvent>(ge->clone_ptr()));

    layers_detach();
    layers.clear();
    layers.reserve(m.layers.size());
    for (const auto & layer : m.layers)
        layers.emplace_back(layer->clone());

    layers_attach();

    // The layers follow this model's run state, not the source's
    set_running(running);

    queue = m.queue;
    use_queuing = m.use_queuing;

    post_sampling_fun = m.post_sampling_fun;
    post_sampling_on = m.post_sampling_on;
    post_sampling_scratch.reset(0u);

    state_order = m.state_order;
    state_start = m.state_start;
    state_member_pos = m.state_member_pos;
    agent_state = m.agent_state;
    agent_carrier = m.agent_carrier;
    state_degree = m.state_degree;
    state_carriers = m.state_carriers;
    state_carrier_degree = m.state_carrier_degree;
    state_index_ready = m.state_index_ready;

    infectious_states = m.infectious_states;
    excluded_states = m.excluded_states;
    state_not_infectious = m.state_not_infectious;
    state_excluded = m.state_excluded;

    transmission_mode = m.transmission_mode;
    transmission_mode_last = m.transmission_mode_last;
    transmission_kappa = m.transmission_kappa;

    tracks = m.tracks;
    st = m.st;
    nh_status_until = m.nh_status_until;
    nh_status_sod = m.nh_status_sod;
    nh_reactions = m.nh_reactions;
    nh_queue = m.nh_queue;
    nh_st_when = m.nh_st_when;
    nh_st_anchor = m.nh_st_anchor;

    agents_data = m.agents_data;
    agents_data_ncols = m.agents_data_ncols;

    rbinomd = m.rbinomd;
    rbinomd_n = m.rbinomd_n;
    rbinomd_fast_lambda = m.rbinomd_fast_lambda;
    rbinomd_use_poisson = m.rbinomd_use_poisson;

    // Figure out the queuing
    if (use_queuing)
        queue.model = this;

    sim_id = m.sim_id;

    return *this;

}

inline DataBase & Model::get_db()
{
    return db;
}

inline const DataBase & Model::get_db() const
{
    return db;
}


inline std::vector<Agent> & Model::get_agents()
{
    return population;
}

inline Agent & Model::get_agent(size_t i)
{
    return population[i];
}

inline std::vector< int > Model::get_agents_stages(int disease) const
{
    if (tracks.empty())
        throw std::logic_error("The model has no natural history.");
    db.check_disease(disease);

    const Track & track = nh_disease(disease, "get_agents_stages()");
    std::vector< int > stages(population.size());
    for (size_t i = 0u; i < population.size(); ++i)
        stages[i] = nh_stage_of(track, population[i].state);

    return stages;
}

inline std::vector< int > Model::get_agents_statuses() const
{
    if (tracks.empty())
        throw std::logic_error("The model has no natural history.");

    std::vector< int > statuses(population.size());
    for (size_t i = 0u; i < population.size(); ++i)
        statuses[i] = nh_status_of(population[i].state);

    return statuses;
}


inline void Model::set_population_size(size_t n)
{

    population.clear();
    population.resize(n);
    state_index_ready = false;

    size_t i = 0u;
    for (auto & p : population)
        p.id = static_cast< int >(i++);

}


inline epiworld_double Model::operator()(std::string_view pname) const {

    const auto iter = param_index.find(pname);
    if (iter == param_index.end())
        throw std::range_error(
            "The parameter '" + std::string(pname) + "' is not in the model."
        );

    return param_values[iter->second];

}

inline size_t Model::size() const {
    return population.size();
}

inline void Model::dist_virus()
{

    // Who can get a virus: no virus, and (with a natural history) a stage of
    // its disease that can be infected. By disease and state first, so the
    // pass over the agents is a lookup.
    std::vector< std::vector< char > > infectable(tracks.size());
    for (const auto & t : tracks)
    {
        auto & inf = infectable[static_cast< size_t >(t.id)];
        inf.resize(static_cast< size_t >(nstates));
        for (size_t c = 0u; c < inf.size(); ++c)
            inf[c] = t.nh->stages[
                static_cast< size_t >(nh_stage_of(t, static_cast< unsigned int >(c)))
            ].infection >= 0;
    }

    auto & buf = assign_buffers;
    for (size_t k = 0u; k < viruses.size(); ++k)
    {

        if (!virus_assign[k].is_set())
            continue;

        buf.eligible.resize(population.size());
        if (!tracks.empty())
        {
            const auto & inf = infectable[static_cast< size_t >(viruses[k]->disease)];
            for (auto & p : population)
                buf.eligible[static_cast< size_t >(p.id)] =
                    (p.virus == nullptr) & inf[p.state];
        }
        else
            for (auto & p : population)
                buf.eligible[static_cast< size_t >(p.id)] = (p.virus == nullptr);

        virus_assign[k].draw(*this, buf);
        const Virus & v = *viruses[k];

        for (const auto & x : buf.out)
        {

            const size_t i  = x.first;
            const int label = x.second;

            if (label == assign::ANY)
            {
                if (!tracks.empty())
                    nh_pending = NH_SEED;
                population[i].set_virus(*this, v);
            }
            else
            {
                if (
                    tracks.empty() || (label < 0) ||
                    (static_cast< size_t >(label) >= nh_track(&v).nh->get_n_stages()) ||
                    !nh_track(&v).nh->is_carrier(label)
                )
                    throw std::logic_error(
                        "The virus \"" + v.get_name() + "\" is assigned to "
                        "the label " + std::to_string(label) + ", which is not "
                        "a carrier stage of its natural history."
                    );
                nh_pending = NH_SEED;
                population[i].set_virus(*this, v, label, Queue::NoOne);
            }
            nh_pending = -1;

        }

        // Apply the events
        events_run();
    }

}

inline void Model::dist_tools()
{

    auto & buf = assign_buffers;
    for (size_t k = 0u; k < tools.size(); ++k)
    {

        if (!tool_assign[k].is_set())
            continue;

        // Everyone can get a tool
        buf.eligible.assign(population.size(), 1);

        tool_assign[k].draw(*this, buf);
        for (const auto & x : buf.out)
            population[x.first].add_tool(*this, *tools[k]);

        // Apply the events
        events_run();

    }

}

inline void Model::chrono_start() {
    time_start = std::chrono::steady_clock::now();
}

inline void Model::chrono_end() {
    time_end = std::chrono::steady_clock::now();
    time_elapsed += (time_end - time_start);
    n_replicates++;
}


inline void Model::add_virus(
    const Virus & v,
    Assign a
    )
{

    // The stages say where a virus takes the agent, and the transitions name
    // the parameters it reads
    if (!v.nh_def)
        throw std::logic_error(
            "The virus \"" + v.get_name() + "\" has no natural history: "
            "declare its stages and transitions (add_stage(), infection(), "
            "rate(), after(), ...) before adding it."
        );

    // The model keeps its own copy (of the derived class, if any); its id and
    // lineage are recorded on the copy
    auto cloned = v.clone_ptr();

    // Its own copy of the natural history, with numbers turned into model
    // parameters (named after the virus). A copy of a disease's virus (a
    // strain, see Virus::strain()) joins that disease; any other virus is a
    // new disease, with a name of its own.
    auto def = std::make_shared< NaturalHistory >(*v.nh_def);
    def->finalize(*this, v.get_name());

    int disease = -1;
    for (const auto & t : tracks)
        if (t.def->get_key() == def->get_key())
            disease = t.id;

    if (disease >= 0)
    {
        const auto & t = tracks[static_cast< size_t >(disease)];
        if (!t.def->same_structure(*def))
            throw std::logic_error(
                "\"" + v.get_name() + "\" is a strain of \"" +
                t.def->get_name() + "\" (a copy of its virus) but its natural "
                "history differs: a strain keeps the stages and transitions "
                "and reads other parameters (use_param()). A virus built from "
                "scratch is a new disease."
            );
    }
    else
    {

        if (running)
            throw std::logic_error("A disease is added to a model between runs.");

        for (const auto & t : tracks)
            if (t.def->get_name() == def->get_name())
                throw std::logic_error(
                    "The model already has a disease named \"" +
                    def->get_name() + "\", and \"" + v.get_name() + "\" is "
                    "not one of its strains (a virus built from scratch is a "
                    "new disease). For a strain, add a copy of the disease's "
                    "virus (Virus::strain()); for a new disease, give its "
                    "natural history another name."
                );

        nh_install(def);
        disease = tracks.back().id;

    }

    cloned->nh_def = def;
    cloned->disease = disease;
    cloned->disease_bit = uint64_t(1) << disease;

    db.record_virus(*cloned, true);
    viruses.push_back(std::shared_ptr<Virus>(std::move(cloned)));
    virus_assign.push_back(std::move(a));

}

inline void Model::add_tool(const Tool & t, Assign a)
{

    // The model keeps its own copy (of the derived class, if any); one added
    // during a run (e.g., by a global event) has its targets resolved now
    auto cloned = t.clone_ptr();
    if (running && !tracks.empty())
        cloned->targets_.resolve(*this, "The tool \"" + cloned->get_name() + "\"", true);
    if (running)
        cloned->layers_.resolve(*this, "The tool \"" + cloned->get_name() + "\"");
    else
        cloned->layers_.resolved = false; // A copy may carry another model's mask
    db.record_tool(*cloned);
    tools.push_back(std::shared_ptr<Tool>(std::move(cloned)));
    tool_assign.push_back(std::move(a));

}

inline void Model::assign_virus(size_t id, Assign a)
{
    if (id >= viruses.size())
        throw std::range_error(
            "There is no virus " + std::to_string(id) + " (the model has " +
            std::to_string(viruses.size()) + ")."
        );
    virus_assign[id] = std::move(a);
}

inline void Model::assign_tool(size_t id, Assign a)
{
    if (id >= tools.size())
        throw std::range_error(
            "There is no tool " + std::to_string(id) + " (the model has " +
            std::to_string(tools.size()) + ")."
        );
    tool_assign[id] = std::move(a);
}

inline void Model::rm_virus(size_t virus_pos)
{

    if (viruses.size() <= virus_pos)
        throw std::range_error(
            std::string("The specified virus (") +
            std::to_string(virus_pos) +
            std::string(") is out of range. ") +
            std::string("There are only ") +
            std::to_string(viruses.size()) +
            std::string(" viruses.")
            );

    // Flipping with the last one
    std::swap(viruses[virus_pos], viruses[viruses.size() - 1]);
    viruses.pop_back();
    std::swap(virus_assign[virus_pos], virus_assign[virus_assign.size() - 1]);
    virus_assign.pop_back();

    return;

}

inline void Model::rm_tool(size_t tool_pos)
{

    if (tools.size() <= tool_pos)
        throw std::range_error(
            std::string("The specified tool (") +
            std::to_string(tool_pos) +
            std::string(") is out of range. ") +
            std::string("There are only ") +
            std::to_string(tools.size()) +
            std::string(" tools.")
            );

    // Flipping with the last one
    std::swap(tools[tool_pos], tools[tools.size() - 1]);

    /* There's an error on windows:
    https://github.com/UofUEpiBio/epiworldR/actions/runs/4801482395/jobs/8543744180#step:6:84

    More clear here:
    https://stackoverflow.com/questions/58660207/why-doesnt-stdswap-work-on-vectorbool-elements-under-clang-win
    */

    tools.pop_back();
    std::swap(tool_assign[tool_pos], tool_assign[tool_assign.size() - 1]);
    tool_assign.pop_back();

    return;

}

inline int Model::today() const {

    if (ndays == 0)
      return 0;

    return this->current_date;
}

inline void Model::next() {

    #ifdef EPI_DEBUG
    // Checking all the agents have proper states
    for (auto & p : population)
    {
        if ((p.state >= nstates) || (p.state < 0))
        {
            throw std::range_error(
                "The agent " + std::to_string(p.id) +
                " has state " + std::to_string(p.state) +
                " which is above the maximum state of " +
                std::to_string(nstates - 1) + "."
            );
        }

        if ((p.state_prev >= nstates) || (p.state_prev < 0))
        {
            throw std::range_error(
                "The agent " + std::to_string(p.id) +
                " has previous state " + std::to_string(p.state_prev) +
                " which is above the maximum state of " +
                std::to_string(nstates - 1) + "."
            );
        }

    }

    #endif

    // Tomorrow's parameters, then the layers see what changed during the step
    // before the next one samples
    apply_param_cycles(today() + 1);
    update_layers();

    db.record();
    ++this->current_date;

    // Advancing the progress bar
    if ((this->current_date >= 1) && verbose)
        pb.next();

    return ;
}

inline Model & Model::run(
    epiworld_fast_uint ndays,
    int seed
)
{

    // Set this model as the current model in scope for this thread.
    // This enables Model::the() calls from agents, etc.

    if (size() == 0u)
        throw std::logic_error("There are no agents in this model!");

    if (nstates == 0u)
        throw std::logic_error(
            std::string("The model has no stages: add a virus with a ") +
            std::string("natural history (Model::add_virus()).")
            );

    // Setting up the number of steps
    this->ndays = ndays;

    if (seed >= 0)
        this->seed(static_cast< size_t >(seed));

    last_seed = seed;

    // From here on get_ndays() is the run's horizon (see is_running()). The
    // flag is cleared however the run ends, exceptions included. (Not with a
    // guard object: GCC 13 at -O2 dropped the guard's store on the exception
    // path, leaving the model "running" after a run that threw.)
    set_running(true);
    try {

        // Starting first infection and tools
        reset();

        // Record the baseline (day 0) and advance to day 1
        next();

        // Initializing the simulation
        chrono_start();

        // Verifying if the user wants to see the progress bar
        if (get_verbose())
        {
            printf_epiworld("Running the model...\n");
        }

        for (epiworld_fast_uint niter = 0; niter < get_ndays(); ++niter)
        {

            #ifdef EPI_DEBUG
            db.n_transmissions_potential = 0;
            db.n_transmissions_today = 0;
            #endif

            // We can execute these components in whatever order the
            // user needs.
            this->update_state();

            // We start with the Global events
            this->run_globalevents();

            // This locks all the changes (the layers, including their rewiring,
            // are updated first)
            this->next();

            // Mutation must happen at the very end of all
            this->mutate_virus();

        }

        // The last reaches the end... (the parameters too: the last day's values)
        this->current_date--;
        apply_param_cycles(today());

    } catch (...) {
        set_running(false);
        throw;
    }
    set_running(false);

    chrono_end();

    sim_id++;

    return *this;

}

inline Model & Model::run_multiple(
    epiworld_fast_uint ndays,
    epiworld_fast_uint nexperiments,
    int seed_,
    std::function<void(size_t,Model*)> fun,
    bool reset,
    bool verbose,
    #ifdef _OPENMP
    int nthreads
    #else
    int
    #endif
)
{

    if (seed_ >= 0)
        this->seed(seed_);

    if (nexperiments == 0u)
        throw std::logic_error("The number of experiments must be above 0.");

    // Seeds will be reproducible by default
    std::vector< int > seeds_n(nexperiments);
    for (auto & s : seeds_n)
    {
        s = static_cast<int>(
            std::floor(
                runif() * static_cast<double>(std::numeric_limits<int>::max())
                )
        );
    }
    // #endif

    if (verbose)
    {
        EPI_DEBUG_NOTIFY_ACTIVE()
    }

    bool old_verb = this->verbose;
    verbose_off();

    #ifdef _OPENMP

    // Not more than the number of experiments
    nthreads =
        static_cast<size_t>(nthreads) > nexperiments ? nexperiments : nthreads;
    
    omp_set_num_threads(nthreads);

    // Generating copies of the model (done serially to avoid races on original)
    std::vector< std::unique_ptr< Model > > these;

    for (size_t i = 1u; i < static_cast<size_t>(nthreads); ++i)
    {
        these.emplace_back(clone_ptr());
    }


    if (verbose)
    {

        printf_epiworld(
            "Starting multiple runs (%i) using %i thread(s)\n",
            static_cast<int>(nexperiments),
            static_cast<int>(nthreads)
        );

    }

    #ifdef EPI_DEBUG
    // Checking the initial state of all the models. Throw an
    // exception if they are not the same.
    for (size_t i = 1; i < static_cast<size_t>(std::max(nthreads - 1, 0)); ++i)
    {

        if (db != these[i]->db)
        {
            throw std::runtime_error(
                "The initial state of the models is not the same"
            );
        }
    }
    #endif

    // Replicates run by this model (thread 0), which counts them itself
    size_t nreplicates_this = 0u;

    #pragma omp parallel shared(these, nreplicates_this) \
        firstprivate(nexperiments, fun, reset, verbose, ndays, seeds_n) \
        default(none)
    {

        // The replicates are split over the team OpenMP actually provides,
        // which can be smaller than nthreads (OMP_THREAD_LIMIT, OMP_DYNAMIC,
        // nested parallel regions, etc.): each thread runs a contiguous block
        // of run ids, the remainder going to the first threads.
        auto iam = static_cast<size_t>(omp_get_thread_num());
        auto nteam = static_cast<size_t>(omp_get_num_threads());
        Model * model_ptr = iam == 0 ? this : &(*these[iam - 1u]);

        size_t base_replicates = nexperiments / nteam;
        size_t remainder = nexperiments % nteam;
        size_t my_replicates = base_replicates + (iam < remainder ? 1u : 0u);
        size_t my_replicates_csum =
            iam * base_replicates + std::min(iam, remainder);

        // Only the first thread reports progress, on its own replicates
        Progress pb_multiple(my_replicates, EPIWORLD_PROGRESS_BAR_WIDTH);

        if (iam == 0)
        {

            nreplicates_this = my_replicates;

            if (verbose)
                pb_multiple.start();

        }

        for (size_t n = 0u; n < my_replicates; ++n)
        {
            size_t run_id = my_replicates_csum + n;
            if (iam == 0)
            {

                // Checking if the user interrupted the simulation
                EPI_CHECK_USER_INTERRUPT(n);

                // Setting the simulation id
                model_ptr->set_sim_id(run_id);

                // Initializing the seed
                model_ptr->run(ndays, seeds_n[run_id]);

                // Only the first one prints
                if (verbose)
                    pb_multiple.next();

            } else {

                // Setting the simulation id
                model_ptr->set_sim_id(run_id);

                // Initializing the seed
                model_ptr->run(ndays, seeds_n[run_id]);

            }

            if (fun)
            {
                // User callbacks often write into shared result containers.
                // Serialize callback execution to avoid callback-induced races.
                #pragma omp critical(epiworld_run_multiple_fun)
                {
                    fun(run_id, model_ptr);
                }
            }

        }

    }

    // Adjusting the number of replicates
    n_replicates += (nexperiments - nreplicates_this);

    #else

    Progress pb_multiple(
        nexperiments,
        EPIWORLD_PROGRESS_BAR_WIDTH
        )
        ;
    if (verbose)
    {

        printf_epiworld(
            "Starting multiple runs (%i)\n",
            static_cast<int>(nexperiments)
        );

        pb_multiple.start();

    }

    for (size_t n = 0u; n < nexperiments; ++n)
    {

        // Checking if the user interrupted the simulation
        EPI_CHECK_USER_INTERRUPT(n);

        set_sim_id(n);
        run(ndays, seeds_n[n]);

        if (fun)
            fun(n, this);

        if (verbose)
            pb_multiple.next();

    }
    #endif

    if (old_verb)
        verbose_on();

    return *this;

}

inline void Model::update_state() {

    // Susceptible states using the default sampler can be updated by pushing
    // infection hazards from the carriers (see model-meat-transmission.hpp) --
    // same distribution, and cheaper while few agents carry a virus. Directed
    // networks always pull: a tie there is kept by its source only (see
    // layer::Network::is_directed()), so it is not visible from both ends.
    //
    // With a post-sampling callback, pull and push report the same contacts.
    if (post_sampling_on)
        post_sampling_scratch.clear();

    // The weights that are parameters, as the step finds them
    contact_weights_refresh(false);

    const bool directed = has_pull_only_layer();

    const bool push =
        transmission_prepare() && !directed && transmission_choose_push();

    transmission_mode_last = push ?
        TransmissionMode::push : TransmissionMode::pull;

    if (push)
    {

        // Susceptibles were handled by the push; only the agents in the other
        // states with an update function are left (see
        // transmission_update_others()).
        transmission_push();
        transmission_update_others();

    }
    else if (use_queuing && !has_queue_blind_layer())
    {

        // Only queued agents, in ascending id order (the order fixes the
        // random number stream).
        //
        // Directed networks (and mixing across groups) visit everyone instead.
        // Registering an agent queues the agents on its own list, which in a
        // directed network are the ones it is exposed to. The ones that can
        // catch something from it are the ones that list *it*, and the queue
        // never sees those.
        queue.for_each_nonzero([this](size_t i) -> void {

            if (queue[i] <= 0)
                return;

            auto & p = population[i];
            if (state_fun[p.state])
                state_fun[p.state](&p, this);

        });

    }
    else
    {

        for (auto & p: population)
            if (state_fun[p.state])
                state_fun[p.state](&p, this);

    }

    if (post_sampling_on)
        post_sampling_dispatch();

    events_run();

}

inline void Model::mutate_virus() {

    // Checking if any virus has mutation
    size_t nmutates = 0u;
    for (const auto & v: viruses)
        if (v->mutation)
            nmutates++;

    if (nmutates == 0u)
        return;

    // Layers the queue does not see (see update_state()) must not start
    // depending on it here: a carrier registered without `Everyone`, or a count
    // left stale by rewiring, would then mutate only with queuing off.
    if (use_queuing && !has_queue_blind_layer())
    {

        queue.for_each_nonzero([this](size_t i) -> void {

            auto & p = population[i];
            if (p.virus != nullptr)
                p.virus->mutate(this);

        });

    }
    else
    {

        for (auto & p: population)
        {

            if (p.virus != nullptr)
                p.virus->mutate(this);

        }

    }


}

inline size_t Model::get_n_viruses() const {
    return db.size();
}

inline size_t Model::get_n_tools() const {
    return tools.size();
}

inline epiworld_fast_uint Model::get_ndays() const {
    return ndays;
}

inline bool Model::is_running() const {
    return running;
}

inline epiworld_fast_uint Model::get_n_replicates() const
{
    return n_replicates;
}

inline size_t Model::get_sim_id() const
{
    return sim_id;
}

inline void Model::set_sim_id(size_t id)
{
    sim_id = id;
}

inline void Model::set_ndays(epiworld_fast_uint ndays) {
    this->ndays = ndays;
}

inline bool Model::get_verbose() const {
    return verbose;
}

inline Model & Model::verbose_on() {
    verbose = true;
    return *this;
}

inline Model & Model::verbose_off() {
    verbose = false;
    return *this;
}



inline void Model::write_data(
    std::string fn_virus_info,
    std::string fn_virus_hist,
    std::string fn_tool_info,
    std::string fn_tool_hist,
    std::string fn_total_hist,
    std::string fn_transmission,
    std::string fn_transition,
    std::string fn_reproductive_number,
    std::string fn_generation_time,
    std::string fn_active_cases,
    std::string fn_outbreak_size,
    std::string fn_hospitalizations
    ) const
{

    db.write_data(
        fn_virus_info, fn_virus_hist,
        fn_tool_info, fn_tool_hist,
        fn_total_hist, fn_transmission, fn_transition,
        fn_reproductive_number, fn_generation_time,
        fn_active_cases, fn_outbreak_size,
        fn_hospitalizations
        );

}


inline std::map<std::string, epiworld_double> Model::params() const
{
    std::map<std::string, epiworld_double> res;
    for (const auto & p : param_index)
        res.emplace(p.first, param_values[p.second]);
    return res;
}

inline void Model::reset() {


    // Restablishing people
    pb = Progress(ndays, 80);

    // The cycles start over (day 1's values)
    apply_param_cycles(1);

    for (auto & p : population)
        p.reset();

    // Who transmits and who is excluded, which the layers read
    state_masks_build();
    contact_weights_refresh(true);

    // The layers come first: what is distributed below (viruses, tools,
    // the global events' set-up) sees the run's contacts -- the queue
    // follows the ties as agents get a virus, and an intervention may edit
    // them.
    for (auto & layer : layers)
    {
        layer->reset_participation(*this);
        layer->reset(*this);
        layer->reset_tracing(population.size());
    }

    // A generator decides the graph's direction at its reset, so the
    // classification waits until every layer has one.
    layers_classify();

    sampled_layer = -1;

    // Everyone is now in the baseline state with no virus; from here on
    // events_run() keeps the index current.
    state_index_build();

    #ifdef EPI_DEBUG
    for (auto & a: population)
    {
        if (a.get_state() != 0u)
            throw std::logic_error("Model::reset population doesn't match."
                "Some agents are not in the baseline state.");
    }
    #endif

    current_date = 0;

    db.reset();

    // This also clears the queue
    if (use_queuing)
        queue.reset();

    // The natural history's per-agent records (and the first stage's queue)
    for (auto & v : viruses)
        v->check_params(*this);

    if (!tracks.empty())
    {
        for (auto & v : viruses)
            if (
                !v->nh_def ||
                ((v->nh_def.get() != nh_track(v.get()).def.get()) &&
                    !nh_track(v.get()).def->same_structure(*v->nh_def))
            )
                throw std::logic_error(
                    "The natural history of the virus \"" + v->get_name() +
                    "\" no longer matches the model's (was it edited after "
                    "add_virus()?)."
                );

        // Several diseases: infections are pulled (several-diseases.md, 4.2)
        if ((tracks.size() > 1u) && (transmission_mode == TransmissionMode::push))
            throw std::logic_error(
                "A model with several diseases pulls infections: set the "
                "transmission mode to \"pull\" or \"auto\", not \"push\"."
            );

        nh_resolve();
        nh_reset();
    }

    // The layers the tools' contact effects act in (with or without a
    // natural history)
    for (auto & t : tools)
        t->layers_.resolve(*this, "The tool \"" + t->get_name() + "\"");

    // The batch of sampled contacts
    if (post_sampling_on)
    {
        post_sampling_scratch.reset(0u);
        post_sampling_prepare_scratch();
    }

    // Re distributing tools and virus
    dist_virus();
    dist_tools();

    // The initial stages, if any
    if (!tracks.empty())
        nh_initial_place();

    // Global events set themselves up for the run. This happens last, with the
    // RNG seeded and the population in its initial state, so that an event that
    // needs to act on the model it is running in (e.g. one that hands a tool to
    // every agent) is in force from day 1 -- global events themselves only run
    // *after* each day's transitions.
    for (auto & event : globalevents)
        event->reset(this);

    events_run();

    // Recording day 0 and advancing to day 1 is handled by Model::run().
    // Keeping reset() side-effect free from virtual next() prevents
    // derived-model update code from running before derived reset state
    // is fully initialized.


}

// Too big to keep here
#include "model-meat-print.hpp"

inline size_t Model::get_n_states() const
{
    return nstates;
}

inline epiworld_double Model::add_param(
    epiworld_double initial_value,
    std::string pname,
    bool overwrite
    ) {

    auto iter = param_index.find(pname);
    if (iter == param_index.end())
    {
        param_index.emplace(std::move(pname), param_values.size());
        param_values.push_back(initial_value);
        // Names now map to positions no other model layout has
        param_layout_id = new_param_layout_id();
    }
    else if (!overwrite)
        throw std::logic_error("The parameter " + pname + " already exists.");
    else
        param_values[iter->second] = initial_value;

    return initial_value;

}

inline Model & Model::read_params(std::string fn, bool overwrite)
{

    auto params_map = read_yaml<epiworld_double>(fn);

    for (auto & p : params_map)
        add_param(p.second, p.first, overwrite);

    return *this;

}

inline epiworld_double Model::get_param(std::string_view pname) const
{
    const auto iter = param_index.find(pname);
    if (iter == param_index.end())
        throw std::logic_error(
            "The parameter " + std::string(pname) + " does not exists."
        );

    return param_values[iter->second];
}

inline bool Model::has_param(std::string_view pname) const
{
    return param_index.find(pname) != param_index.end();
}

inline void Model::set_param(std::string_view pname, epiworld_double value)
{
    auto iter = param_index.find(pname);
    if (iter == param_index.end())
        throw std::logic_error(
            "The parameter '" + std::string(pname) + "' does not exists."
        );

    param_values[iter->second] = value;

    return;

}

inline epiworld_double Model::par(std::string_view pname) const
{
    const auto iter = param_index.find(pname);
    if (iter == param_index.end())
        throw std::logic_error(
            "The parameter '" + std::string(pname) + "' does not exists."
        );
    return param_values[iter->second];
}

inline ParamId Model::get_param_id(std::string_view pname) const
{
    const auto iter = param_index.find(pname);
    if (iter == param_index.end())
        throw std::logic_error(
            "The parameter '" + std::string(pname) + "' does not exists."
        );
    return ParamId{iter->second};
}

inline void Model::par_out_of_range(ParamId id) const
{
    throw std::out_of_range(
        "The parameter position " + std::to_string(id.idx) +
        " is out of range (the model has " +
        std::to_string(param_values.size()) + " parameters)."
    );
}

inline void Model::set_param_at(ParamId id, epiworld_double value)
{
    if (id.idx >= param_values.size())
        throw std::out_of_range(
            "The parameter position " + std::to_string(id.idx) +
            " is out of range (the model has " +
            std::to_string(param_values.size()) + " parameters)."
        );
    param_values[id.idx] = value;
}

inline void Model::set_param_cycle(
    std::string_view pname, std::vector< epiworld_double > values
)
{
    if (is_running())
        throw std::logic_error(
            "set_param_cycle(\"" + std::string(pname) + "\"): a cycle is set "
            "between runs."
        );

    if (values.empty())
        throw std::length_error(
            "set_param_cycle(\"" + std::string(pname) + "\"): the cycle has "
            "no values."
        );

    param_cycles[get_param_id(pname).idx] = std::move(values);
}

inline void Model::clear_param_cycle(std::string_view pname)
{
    if (is_running())
        throw std::logic_error(
            "clear_param_cycle(\"" + std::string(pname) + "\"): a cycle is "
            "cleared between runs."
        );

    param_cycles.erase(get_param_id(pname).idx);
}

inline bool Model::has_param_cycle(std::string_view pname) const
{
    return param_cycles.count(get_param_id(pname).idx) > 0u;
}

inline void Model::apply_param_cycles(int day)
{
    const size_t d = static_cast< size_t >(std::max(day - 1, 0));
    for (const auto & [idx, values] : param_cycles)
        param_values[idx] = values[d % values.size()];
}

#define DURCAST(tunit,txtunit) {\
        elapsed       = std::chrono::duration_cast<std::chrono:: tunit>(\
            time_end - time_start).count(); \
        elapsed_total = std::chrono::duration_cast<std::chrono:: tunit>(time_elapsed).count(); \
        abbr_unit     = txtunit;}

inline void Model::get_elapsed(
    std::string unit,
    epiworld_double * last_elapsed,
    epiworld_double * total_elapsed,
    std::string * unit_abbr,
    bool print
) const {

    // Preparing the result
    epiworld_double elapsed, elapsed_total;
    std::string abbr_unit;

    // Figuring out the length
    if (unit == "auto")
    {

        size_t tlength = std::to_string(
            static_cast<int>(floor(time_elapsed.count()))
            ).length();

        if (tlength <= 1)
            unit = "nanoseconds";
        else if (tlength <= 3)
            unit = "microseconds";
        else if (tlength <= 6)
            unit = "milliseconds";
        else if (tlength <= 8)
            unit = "seconds";
        else if (tlength <= 9)
            unit = "minutes";
        else
            unit = "hours";

    }

    if (unit == "nanoseconds")       DURCAST(nanoseconds,"ns")
    else if (unit == "microseconds") DURCAST(microseconds,"\xC2\xB5s")
    else if (unit == "milliseconds") DURCAST(milliseconds,"ms")
    else if (unit == "seconds")      DURCAST(seconds,"s")
    else if (unit == "minutes")      DURCAST(minutes,"m")
    else if (unit == "hours")        DURCAST(hours,"h")
    else
        throw std::range_error("The time unit " + unit + " is not supported.");


    if (last_elapsed != nullptr)
        *last_elapsed = elapsed;
    if (total_elapsed != nullptr)
        *total_elapsed = elapsed_total;
    if (unit_abbr != nullptr)
        *unit_abbr = abbr_unit;

    if (!print)
        return;

    if (n_replicates > 1u)
    {
        printf_epiworld("last run elapsed time : %.2f%s\n",
            elapsed, abbr_unit.c_str());
        printf_epiworld("total elapsed time    : %.2f%s\n",
            elapsed_total, abbr_unit.c_str());
        printf_epiworld("total runs            : %i\n",
            static_cast<int>(n_replicates));
        printf_epiworld("mean run elapsed time : %.2f%s\n",
            elapsed_total/static_cast<epiworld_double>(n_replicates), abbr_unit.c_str());

    } else {
        printf_epiworld("last run elapsed time : %.2f%s.\n", elapsed, abbr_unit.c_str());
    }
}

inline void Model::set_user_data(std::vector< std::string > names)
{
    db.set_user_data(names);
}

inline void Model::add_user_data(epiworld_fast_uint j, epiworld_double x)
{
    db.add_user_data(j, x);
}

inline void Model::add_user_data(std::vector<epiworld_double> x)
{
    db.add_user_data(x);
}

inline UserData & Model::get_user_data()
{
    return db.get_user_data();
}

inline void Model::add_globalevent(
    std::function<void(Model*)> fun,
    std::string name,
    int date
)
{
    auto event = GlobalEvent(fun, name, date);
    add_globalevent(event);

}

inline void Model::add_globalevent(
    GlobalEvent & action
)
{
    auto ptr = action.clone_ptr();
    globalevents.push_back(GlobalEventPtr(std::move(ptr)));
}

inline GlobalEvent & Model::get_globalevent(
    std::string name
)
{

    for (auto & a : globalevents)
        if (a->get_name() == name)
            return *a;

    throw std::logic_error("The global action " + name + " was not found.");

}

inline bool Model::has_globalevent(std::string_view name) const
{
    for (const auto & a : globalevents)
        if (a->get_name() == name)
            return true;
    return false;
}

inline GlobalEvent & Model::get_globalevent(
    size_t index
)
{

    if (index >= globalevents.size())
        throw std::range_error("The index " + std::to_string(index) + " is out of range.");

    return *globalevents[index];

}

// Remove implementation
inline void Model::rm_globalevent(
    std::string name
)
{

    for (auto it = globalevents.begin(); it != globalevents.end(); ++it)
    {
        if ((*it)->get_name() == name)
        {
            globalevents.erase(it);
            return;
        }
    }

    throw std::logic_error("The global action " + name + " was not found.");

}

// Same as above, but the index implementation
inline void Model::rm_globalevent(
    size_t index
)
{

    if (index >= globalevents.size())
        throw std::range_error("The index " + std::to_string(index) + " is out of range.");

    globalevents.erase(globalevents.begin() + index);

}

inline size_t Model::get_n_globalevents() const
{
    return globalevents.size();
}

inline void Model::run_globalevents()
{

    // An infection added by an event is not one drawn from a layer
    sampled_layer = -1;

    for (auto & event: globalevents)
    {
        event->operator()(this, today());
        events_run();
    }    

}

inline void Model::add_layer_ptr(
    std::shared_ptr< ContactLayer > layer
)
{

    if (!layer)
        throw std::invalid_argument("Cannot add a null contact layer.");

    if (layer->model != nullptr)
        throw std::logic_error(
            "The contact layer '" + layer->get_name() + "' already belongs to "
            "a model; a layer belongs to one model at most (add a copy)."
        );

    // Layers are part of the model's setup: a run resets them all before day 0
    if (running)
        throw std::logic_error(
            "Cannot add the contact layer '" + layer->get_name() + "' during a "
            "run; add layers before calling run()."
        );

    if (has_layer(layer->get_name()))
        throw std::logic_error(
            "There is already a contact layer named '" + layer->get_name() + "'."
        );

    layers.push_back(std::move(layer));
    layers_attach();

}

inline size_t Model::get_n_layers() const
{
    return layers.size();
}

inline bool Model::has_layer(std::string_view name) const
{
    for (const auto & layer : layers)
        if (layer->get_name() == name)
            return true;

    return false;
}

inline size_t Model::get_layer_id(std::string_view name) const
{
    for (const auto & layer : layers)
        if (layer->get_name() == name)
            return layer->get_id();

    throw std::out_of_range(
        "There is no contact layer named '" + std::string(name) + "'."
    );
}

inline ContactLayer & Model::get_layer(size_t id)
{
    if (id >= layers.size())
        throw std::out_of_range(
            "Contact layer " + std::to_string(id) + " is out of range (the model has " +
            std::to_string(layers.size()) + ")."
        );

    return *layers[id];
}

inline ContactLayer & Model::get_layer(std::string_view name)
{
    return *layers[get_layer_id(name)];
}

inline void Model::set_running(bool value)
{
    running = value;
    for (auto & layer : layers)
        layer->in_run = value;
}

inline void Model::update_layers()
{
    for (auto & layer : layers)
    {
        layer->apply_closure(today());
        layer->update(*this);
    }
}

inline void Model::layers_attach()
{

    network_layers.clear();
    for (size_t i = 0u; i < layers.size(); ++i)
    {
        layers[i]->id = i;
        layers[i]->model = this;
        if (auto * net = layers[i]->as_network())
            network_layers.push_back(net);
    }

    layers_classify();

}

inline void Model::layers_detach()
{

    for (auto & layer : layers)
    {
        layer->model = nullptr;
        layer->in_run = false;
    }

    network_layers.clear();
    group_layers.clear();

}

inline size_t Model::network_degree(size_t id) const
{

    size_t deg = 0u;
    for (const auto * net : network_layers)
        if (id < net->ties.size())
            deg += net->ties[id].size();

    return deg;

}

inline void Model::layers_classify()
{

    pull_only = false;
    queue_blind = false;
    group_layers.clear();
    for (const auto & layer : layers)
    {
        pull_only = pull_only || !layer->supports_push();
        queue_blind = queue_blind || !layer->supports_queue();

        auto * mix = layer->as_mixing();
        if ((mix != nullptr) && mix->supports_queue())
            group_layers.push_back(mix);
    }

}

inline void Model::network_tie_changed(
    size_t i, int di,
    size_t j, int dj
)
{

    state_index_degree(i, di);
    state_index_degree(j, dj);

    // Each end that gained (lost) the tie now credits (no longer credits) the
    // other end's registrations
    if (use_queuing)
        queue.notify_ties_changed(i, di, j, dj);

}

inline void Model::network_ties_swapped(
    size_t i, size_t j,
    size_t k, size_t l,
    bool directed
)
{

    // Nobody's degree changed, so the degree sums need nothing
    if (use_queuing)
        queue.notify_edges_swapped(i, j, k, l, directed);

}

inline void Model::group_member_moved(
    size_t i,
    const std::vector< size_t > * from,
    const std::vector< size_t > * to
)
{

    if (use_queuing)
        queue.notify_group_changed(i, from, to);

}

inline void Model::queuing_on()
{
    use_queuing = true;
}

inline Model & Model::queuing_off()
{
    use_queuing = false;
    return *this;
}

inline bool Model::is_queuing_on() const
{
    return use_queuing;
}

inline Queue & Model::get_queue()
{
    return queue;
}

inline const std::vector< VirusPtr > & Model::get_viruses() const
{
    return viruses;
}

inline const std::vector< ToolPtr > & Model::get_tools() const
{
    return tools;
}

inline Virus & Model::get_virus(size_t id)
{

    if (viruses.size() <= id)
        throw std::length_error("The specified id for the virus is out of range");

    return *viruses[id];

}

inline Virus & Model::get_virus(std::string_view name)
{

    for (auto & v : viruses)
        if (v->get_name() == name)
            return *v;

    throw std::logic_error("The virus " + std::string(name) + " was not found.");

}

inline Tool & Model::get_tool(size_t id)
{

    if (tools.size() <= id)
        throw std::length_error("The specified id for the tools is out of range");

    return *tools[id];

}

inline Tool & Model::get_tool(std::string_view name)
{
    for (auto & t : tools)
        if (t->get_name() == name)
            return *t;

    throw std::logic_error("The tool " + std::string(name) + " was not found.");

}

inline bool Model::has_virus(std::string_view name) const
{
    for (const auto & v : viruses)
        if (v->get_name() == name)
            return true;

    return false;
}

inline bool Model::has_tool(std::string_view name) const
{
    for (const auto & t : tools)
        if (t->get_name() == name)
            return true;
    return false;
}


inline void Model::set_agents_data(double * data_, size_t ncols_)
{
    agents_data = data_;
    agents_data_ncols = ncols_;
}

inline double * Model::get_agents_data() {
    return this->agents_data;
}

inline size_t Model::get_agents_data_ncols() const {
    return this->agents_data_ncols;
}


inline void Model::set_name(std::string name)
{
    this->name = name;
}

inline std::string Model::get_name() const
{
    return this->name;
}

#define VECT_MATCH(a, b, c) \
    EPI_DEBUG_FAIL_AT_TRUE(a.size() != b.size(), c) \
    for (size_t __i = 0u; __i < a.size(); ++__i) \
    {\
        EPI_DEBUG_FAIL_AT_TRUE(a[__i] != b[__i], c) \
    }

inline bool Model::operator==(const Model & other) const
{
    EPI_DEBUG_FAIL_AT_TRUE(name != other.name, "names don't match")
    EPI_DEBUG_FAIL_AT_TRUE(db != other.db, "database don't match")

    VECT_MATCH(population, other.population, "population doesn't match")

    EPI_DEBUG_FAIL_AT_TRUE(
        agents_data != other.agents_data,
        "Model:: agents_data don't match"
    )

    EPI_DEBUG_FAIL_AT_TRUE(
        agents_data_ncols != other.agents_data_ncols,
        "Model:: agents_data_ncols don't match"
    )

    // Viruses -----------------------------------------------------------------
    EPI_DEBUG_FAIL_AT_TRUE(
        viruses.size() != other.viruses.size(),
        "Model:: viruses.size() don't match"
        )

    for (size_t i = 0u; i < viruses.size(); ++i)
    {
        EPI_DEBUG_FAIL_AT_TRUE(
            *viruses[i] != *other.viruses[i],
            "Model:: *viruses[i] don't match"
        )

    }

    // Tools -------------------------------------------------------------------
    EPI_DEBUG_FAIL_AT_TRUE(
        tools.size() != other.tools.size(),
        "Model:: tools.size() don't match"
        )

    for (size_t i = 0u; i < tools.size(); ++i)
    {
        EPI_DEBUG_FAIL_AT_TRUE(
            *tools[i] != *other.tools[i],
            "Model:: *tools[i] don't match"
        )

    }

    EPI_DEBUG_FAIL_AT_TRUE(
        param_values.size() != other.param_values.size(),
        "Model:: () don't match"
    )

    EPI_DEBUG_FAIL_AT_TRUE(
        // By name, so the order parameters were added in does not matter
        params() != other.params(),
        "Model:: parameters don't match"
    )

    // The cycles, by name too
    auto cycles_by_name = [](const Model & m) {
        std::map< std::string, std::vector< epiworld_double > > res;
        for (const auto & p : m.param_index)
        {
            const auto c = m.param_cycles.find(p.second);
            if (c != m.param_cycles.end())
                res.emplace(p.first, c->second);
        }
        return res;
    };

    EPI_DEBUG_FAIL_AT_TRUE(
        cycles_by_name(*this) != cycles_by_name(other),
        "Model:: parameter cycles don't match"
    )

    EPI_DEBUG_FAIL_AT_TRUE(
        ndays != other.ndays,
        "Model:: ndays don't match"
    )

    VECT_MATCH(
        states_labels,
        other.states_labels,
        "state labels don't match"
    )

    EPI_DEBUG_FAIL_AT_TRUE(
        nstates != other.nstates,
        "Model:: nstates don't match"
    )

    EPI_DEBUG_FAIL_AT_TRUE(
        verbose != other.verbose,
        "Model:: verbose don't match"
    )

    EPI_DEBUG_FAIL_AT_TRUE(
        current_date != other.current_date,
        "Model:: current_date don't match"
    )

    // Global events are held by pointer and deep-copied when a model is copied,
    // so they must be compared through the pointer (as viruses and tools are).
    EPI_DEBUG_FAIL_AT_TRUE(
        globalevents.size() != other.globalevents.size(),
        "Model:: globalevents.size() don't match"
    )

    for (size_t i = 0u; i < globalevents.size(); ++i)
    {
        EPI_DEBUG_FAIL_AT_TRUE(
            *globalevents[i] != *other.globalevents[i],
            "Model:: *globalevents[i] don't match"
        )
    }

    EPI_DEBUG_FAIL_AT_TRUE(
        queue != other.queue,
        "Model:: queue don't match"
    )


    EPI_DEBUG_FAIL_AT_TRUE(
        use_queuing != other.use_queuing,
        "Model:: use_queuing don't match"
    )

    EPI_DEBUG_FAIL_AT_TRUE(
        transmission_mode != other.transmission_mode,
        "Model:: transmission_mode don't match"
    )

    EPI_DEBUG_FAIL_AT_TRUE(
        transmission_kappa != other.transmission_kappa,
        "Model:: transmission_kappa don't match"
    )

    return true;

}

inline void Model::draw(
    DiagramType diagram_type,
    const std::string & fn_output,
    bool self
) {

    ModelDiagram diagram;

    diagram.draw_from_data(
        diagram_type,
        states_labels,
        this->get_db().get_transition_probability(Margin::pair).values,
        fn_output,
        self
    );

    return;

}

inline void Model::record_hospitalization(Agent & agent)
{
    db.record_hospitalization(agent);
}

inline void Model::get_hospitalizations(
    std::vector<int> & date,
    std::vector<int> & virus_id,
    std::vector<int> & tool_id,
    std::vector<int> & count,
    std::vector<double> & weight
) const
{
    db.get_hospitalizations(date, virus_id, tool_id, count, weight);
}

#undef VECT_MATCH
#undef DURCAST
#undef CASES_PAR
#undef CASE_PAR
#undef CHECK_INIT
#endif
