# epiworldR 1.0.0-0 (development)

Tracks the epiworld 1.0.0 development branch (`v1-layers`), where contacts
come from contact layers. This is a breaking release: code written for 0.x
needs the changes below, and removed functions are defunct (calling them is an
error that names the replacement; see `?"epiworldR-defunct"`).

* Re-vendored to epiworld `2d34b4db` (Phase 7a, UofUEpiBio/epiworld#393).
  A stage's contact weight can be a fraction: `set_contact(virus, stage, w)`
  takes a number in `[0, 1]` (it was 0 or 1 in practice; a number outside the
  range is an error) or the name of a model parameter, read at every step.
  The new `set_contact_reduction(virus, stage, param)` takes 1 minus the
  parameter (e.g., a reduction of contacts). A weight thins the contacts: a
  contact with an agent of weight `w` happens with `w` times the probability,
  weights multiply between agents, and a thinned contact is not logged by
  `enable_tracing()`. A weight of 0 as a number still takes the agents out of
  every layer; as a parameter, the agents stay in the layers and 0 thins all
  their contacts. A parameter outside `[0, 1]` is an error when the model reads
  it. `get_stages()` adds the columns `contact_param` and `contact_reduction`
  when a virus has a parameter weight. Weights of 0 and 1 take no random
  draw, so results of existing code do not change.

* Re-vendored to epiworld `7d731a63` (Phase 6b, UofUEpiBio/epiworld#389).
  Runs are faster: the model keeps the hazard `-log(1 - p)` of the last
  probability it saw (consecutive contacts usually share it) and computes new
  ones with epiworld's own `log1m()`. Random graphs and geometric stage
  durations use the same functions. Results have the same distribution as in
  Phase 6a, but a run with the same seed can diverge from 6a's where a
  last-bit difference flips one draw. For C++ code (`cpp_source_epiworld()`
  extensions): `dpois()`, `dgenint()`, `gen_int_mean()` and `log_factorial()`
  moved into the new namespace `epiworld::math`, with `log1m()`,
  `logistic()`, `logit()` and `geometric_skip()`, so existing calls need the
  `math::` prefix. The C++ library also has a
  [migration guide](https://github.com/UofUEpiBio/epiworld/blob/v1-layers/docs/impl/migrating-to-1.0.md).

* Exposures are now independent (epiworld Phase 6a, UofUEpiBio/epiworld#388).
  A susceptible agent escapes infection with probability `prod((1 - p)^w)`
  over its infected contacts in every layer, where `w` is the weight of the
  contact's layer (1 unless set). If it is infected, the infector is drawn in
  proportion to its hazard `-w log(1 - p)` (uniformly among the contacts with
  `p = 1`, if any). No transmission mode reproduces earlier runs, `"pull"`
  included. Until now the draw was
  conditioned on at most one transmission (`1 / (1 + sum of odds)`), which
  lowered the probability of infection as contacts piled up. A layer's
  weight (`set_weight()`) now multiplies the hazard, so a contact counts as
  `1 - (1 - p)^weight`; before, it scaled the odds. **Results change**:
  infection is more likely when agents have several infected contacts, so
  parameters calibrated with 0.x should be recalibrated. The C++ headers are
  re-vendored (epiworld `bb78cbbd`).

* Models with a mixing layer can be pushed (`set_transmission_mode()`): an
  infected agent adds its infection hazards to the agents a mixing layer draws for it,
  each as likely as their own pull would draw it, so the distribution of
  infections is the same. The default, `"auto"`, now pushes them while few
  agents are infected, which is much faster with a contact matrix; results
  of models with a mixing layer change (same distribution, other random
  numbers); `set_transmission_mode(model, "pull")` gave the old runs back
  until independent exposures (above) changed results in both modes. Also, a run that ends in an error no longer leaves the model unable
  to take settings between runs. The C++ headers are re-vendored (epiworld
  `da6bdcb6`, Phases 4d and 5: UofUEpiBio/epiworld#384, #386).

* Contact layers can follow a schedule: `set_schedule()` takes a logical
  vector that repeats (e.g., weekdays), and a day off the schedule has no
  contacts in the layer; `clear_schedule()`, `has_schedule()` and
  `is_scheduled()` inspect it. Mixing layers with contact probabilities can
  have persistence: `set_pools()` gathers groups into pools and
  `set_persistence()` keeps each agent in its usual group with some
  probability a day, otherwise in another group of its pool (familiar
  strangers); `get_usual_group()`, `get_pools()`, `get_persistence()` and
  `clear_persistence()` go with them. `set_param_cycle()` makes a model
  parameter follow a cycle (e.g., a contact rate higher on weekends), with
  `clear_param_cycle()` and `has_param_cycle()`. The C++ headers are
  re-vendored (epiworld `fe1e229d`, Phase 4c: UofUEpiBio/epiworld#383).

* Contact layers can exclude agents by status with `exclude_status()` and
  report exclusions with `get_excluded_statuses()`. `close_layer()` and
  `reopen_layer()` stop and resume contacts, with `is_layer_closed()` reporting
  today's closure. Tools can restrict susceptibility and transmission
  reductions to named layers with `add_layer_target_tool()` and
  `set_layer_targets_tool()`; `get_layer_targets_tool()` and
  `clear_layer_targets_tool()` inspect and remove those targets. Recovery
  and death effects are unaffected by layer targets.
  `ModelSIRLogit()` and `ModelDiffNet()` sample their own contacts and now
  honor closed layers and excluded statuses too. Two fixes change their
  results: `ModelSIRLogit()` no longer lets carriers of contact weight 0
  transmit, and `ModelDiffNet()` reads the transmission reduction of the
  neighbor, not of the adopting agent (it changes results with tools that
  reduce transmission). The C++ headers are re-vendored (epiworld
  `a4cb34dc`, Phase 4a and 4b: UofUEpiBio/epiworld#380, #381).

## Breaking changes

* **Several diseases per model** (epiworld NH-5): a model can hold several
  diseases, each with its own stages, on the same population, layers and
  statuses; an agent carries one infection at a time (recovered from one, it
  can catch another). A virus built with `virus()` is a disease; a copy of it,
  `strain(virus, name)` (or `clone_epi()`), is a strain of the same disease.
  `get_diseases(model)` lists them (see `?diseases`).
  - **Every output has a `disease` column first** (`get_hist_total()`,
    `get_hist_virus()`, `get_hist_tool()`, `get_today_total()`,
    `get_hist_transitions()`, `get_hist_transition_matrix()`,
    `get_transmissions()`, `get_reproductive_number()`,
    `get_generation_time()`, `get_active_cases()`, `get_outbreak_size()`,
    `get_hospitalizations()`, and the `run_multiple()` savers), with one
    disease too, and a `disease` argument (a name; `NULL`, the default, is
    every disease, one after the other).
  - What refers to one disease's stages takes `disease`, required when the
    model has several: `get_stages()`, `get_stage()`, `get_agents_stages()`,
    `set_initial()`, `fire()`, and `get_hist_transition_matrix()`'s array and
    plot (`plot_incidence(model, disease = )`). Plots of the history show one
    panel per disease.
  - `get_transition_probability(model, margin = "pair", disease = NULL,
    normalize = TRUE)`: the matrix over the pair of status and stage, the stage,
    or the status. Before a run it is empty (0 x 0).
  - **Tools and layers target diseases, by name**: `add_target_tool(tool,
    disease)`, `set_targets_tool(tool, diseases)` and `get_targets_tool()`
    (names) replace the targets by virus lineage; with several diseases, a tool
    must name its diseases. `add_target_layer(layer, disease)` and
    `get_targets_layer()` replace `add_virus_target()`, now defunct, as is
    `get_lineage_virus()`.
  - `get_hist_virus_transitions()`: the declared transitions by virus
    (strain); over a disease's viruses they add up to `get_hist_transitions()`.

* **Natural histories** (epiworld NH-1 to NH-3): a virus carries the course of
  the disease, its **stages** and the **transitions** between them, and the
  first virus added gives the model its stages. Build one with `virus(name)`,
  `add_stage(virus, label, infectious, carrier)`, and `add_infection()`,
  `add_rate()`, `add_after()` (a duration: `duration_fixed()`,
  `duration_geometric()`, `duration_lognormal()`, `duration_gamma()`) and
  `add_external()`; stages and transitions are named by their labels. A
  transition's value is a number, a model parameter's name, `value_inverse()`,
  `value_complement()`, `value_fun()` (an R function) or `rate_fun_logit()`.
  `set_contact(virus, stage, weight)` sets a stage's contact weight (0 takes
  its agents out of every layer). The states and their update functions are
  defunct: `add_state()`, `set_state_function()`, `update_fun_rate()`,
  `update_fun_susceptible()`, `virus_set_state()`, `set_infectious_states()`
  and `get_infectious_states()` (a stage is declared infectious), `get_states()`
  (`get_stages()`, `get_statuses()`), `get_state()` (`get_stage()`,
  `get_status()`), `get_agents_states()` (`get_agents_stages()`,
  `get_agents_statuses()`), `change_state()` (`fire(model, transition, agent)`
  applies a declared transition), and the virus's values: `set_prob_infecting()`,
  `set_prob_recovery()`, `set_prob_death()`, `set_incubation()` (and their
  `_ptr` and `_fun` forms) and `virus_fun_logit()` (`rate_fun_logit()`).
  `draw_natural_history()` draws a model's stages and transitions from their
  declarations (one unlabeled arrow per pair of stages a transition joins).

* **Placement** (`help("assign")`): one vocabulary says who has the virus or a
  tool, or starts in a stage, at the start of each run: `assign_share()`,
  `assign_count()`, `assign_shares()`, `assign_counts()` (labels: stages, or
  groups), `assign_group_shares()`, `assign_group_counts()` (a share of each
  group of a mixing layer), `assign_agents()`, `assign_labels()` and
  `assign_by()`. `add_virus(model, virus, assign)` and `add_tool(model, tool,
  assign)` take it, `assign_virus()` and `assign_tool()` change it, and
  `set_initial(model, assign)` places agents in stages without the virus
  (replacing `initial_states()`). `virus()` and `tool()` no longer take a
  prevalence, and `set_distribution_virus()`, `set_distribution_tool()`, the
  `distribute_virus_*()` and `distribute_tool_*()` functions, `add_virus_n()`
  and `add_tool_n()` are defunct. A mixing layer's `groups` take a placement,
  so `grouping_random(sizes)` is `assign_counts(sizes)` (or
  `assign_shares()`, whose shares are of all the agents).

* **Statuses and the outputs**: a model may also have statuses (where agents
  are: free, quarantined, isolated, hospitalized; `ModelSEIRQuarantine()`), so
  the outputs keep status and stage apart. `get_hist_total()`,
  `get_hist_virus()` and `get_hist_tool()` have `status` and `stage` columns
  (a model without statuses has one, `"Free"`); `get_today_total()` returns a
  data frame (`status`, `stage`, `counts`) instead of a named vector;
  `get_hist_transition_matrix()` has `status_from`, `stage_from`, `status_to`
  and `stage_to`; and so do the results of `run_multiple_get_results()`. The
  new `get_hist_transitions()` counts each declared transition by day. Plots
  show stages.

* **The registry**: every built-in model whose arguments are numbers is built
  by `make_model(id, values, virus_name)`; `list_models()` and
  `get_model_info(id)` list the models and their arguments (names, defaults,
  limits, descriptions). The named constructors (`ModelSIR()`, `ModelSEIR()`,
  `ModelSIRD()`, `ModelSEIRD()`, `ModelSIS()`, `ModelSISD()`, `ModelSURV()`,
  `ModelSEIRQuarantine()`) call it with the same arguments; the registry checks
  the values. The per-model `add_virus()` methods are gone: a second virus is a
  strain of the model's own, a copy (`clone_epi(get_virus(model, 0))`) with
  its own name whose transitions may read other parameters (`use_param()`).
  The SEIR family's last stage is "Removed".

* **Variants by id**: a virus gets its id (and lineage) when it is added to a
  model; the model keeps its own copy, so target a tool with the model's copy
  (`add_target_tool(tool, get_virus(model, 1))`). `globalevent_tool()` gives
  agents the model's copy of the tool.

* Values and placements that call R (`value_fun()`, `assign_by()`) make
  `run_multiple()` use one thread, as `globalevent_fun()` does.

* A model's states describe the course of infection; its layers describe who
  meets whom (a model can still carry several viruses). The models that
  differed only in where contacts come from are defunct: `ModelSIRMixing()` and
  `ModelSEIRMixing()` are `ModelSIR()` and `ModelSEIR()` with
  `add_layer(model, layer_mixing(name, groups, contact_matrix = ...))` (the
  same runs); `ModelSIRCONN()`, `ModelSEIRCONN()`, `ModelSIRDCONN()` and
  `ModelSEIRDCONN()` are the base model with a random-mixing layer (everyone in
  one group, a contact matrix of 1, and `set_contact_rate(layer, "Contact
  rate")`; contacts are now distinct, not drawn with replacement); and
  `ModelSEIRMixingQuarantine()` is the new `ModelSEIRQuarantine()`, which runs
  on any layers and traces each of them.

* Parameters and arguments are named for what the code does:
  `transmission_rate` is `transmission_prob` ("Transmission probability", a
  probability per contact), `incubation_days` is `latent_period` ("Latent
  period", the mean days in Exposed), and in the quarantine model
  `days_undetected`, `contact_tracing_success_rate` and
  `contact_tracing_days_prior` are `detection_delay`, `contact_tracing_prob`
  and `contact_tracing_window`.

* `layer_mixing()` no longer takes `infectious_states` and
  `available_states`: every agent of a group can be met, and the model says
  once which stages transmit, for every layer (now the infectious stages of
  its natural history, above; e.g., Infected, not Exposed, in `ModelSEIR()`).

* `set_contact_rate(layer, param)` makes a mixing layer's contacts a model
  parameter times its contact matrix, read every day, so global events and
  calibration can change them.

* The population size is given to the model constructor, and only there:
  `ModelSIR(name, n, ...)`, and likewise `ModelSEIR()`, `ModelSIS()`,
  `ModelSISD()`, `ModelSIRD()`, `ModelSEIRD()`, `ModelSURV()`,
  `ModelSIRLogit()`, `ModelDiffNet()` and `Model(n)`.

* Networks are contact layers. Network models start with no contacts: add a
  network layer with `add_layer(model, layer_network(name, graph))`, where
  `graph` is a generator (`graph_smallworld()`, `graph_bernoulli()`,
  `graph_sbm()`), which draws a new network for every run and replicate, or a
  fixed network (`graph_edgelist()`). `agents_smallworld()`,
  `agents_from_edgelist()`, `agents_sbm()` and `get_network()` are defunct.
  Agents are exposed through every layer of their model in one draw (a
  network added to a mixing model transmits too), except in the connected
  models (`ModelSIRCONN()`, ...), which ignore layers for now.

* `get_transmissions()` gains a `layer` column: the id of the layer the
  infection came through (`-1` for seeds), which `get_layer(model, id)`
  retrieves. `set_weight(layer, param)` multiplies the hazard of infection
  through a layer by a model parameter, and `add_virus_target(layer, virus)`
  restricts a layer to some viruses.

* A layer object is the model's layer: `get_layer(model, name)` retrieves it,
  and edits through it (`add_edge()`, `rm_edge()`) change the model. Edits made
  during a run last for that run; edits between runs are kept. The ties of a
  network layer are read with `get_edgelist(layer)`; `has_edge()` and
  `set_rewiring(layer, rewire_degseq(param))` are new.

* `get_contact_matrix()` and `set_contact_matrix()` take the mixing layer
  (`get_layer(model, "mixing")`) instead of the model. The `as_backup`
  argument is gone: a matrix set between runs is kept, one set during a run
  lasts for that run.

* `bubbles()` gains `layer`, the network layer that `ties = "complete"` adds
  ties to.

* Mixing layers are created with `layer_mixing(name, groups,
  infectious_states, available_states, contact_matrix, contact_prob)` and
  added to any model. A contact matrix gives the contacts per day across
  groups; `contact_prob` gives contacts within groups only, as the probability
  that two members of a group meet on a given day (`1` makes every group a
  clique, e.g., households, with no ties stored). `set_contact_prob()`,
  `get_contact_prob()`, `get_group()`, `set_group()` and `members_of()` are
  new.

* The mixing models draw distinct contacts: each agent meets each infectious
  member of a group at most once a day. Results for a given seed change (the
  expected number of contacts does not).

* Any layer can log the contacts it samples: `enable_tracing(layer,
  max_contacts)`, `disable_tracing(layer)`, `is_tracing(layer)`, and
  `get_tracing(layer)`, which returns the log of the last run as a data frame
  (`source`, `contact`, `day`).

* A traced mixing layer with contact probabilities also keeps the run's
  history of moves and absences: `groupmates_of(layer, agent, from, to)`
  returns who shared a group with the agent, both present, with the last day
  and the number of days they did (contact tracing by membership).

* A mixing layer whose groups do not cover the model's agents is an error
  when the model runs (before, `add_layer()` checked it).

* `distribute_tool_to_groups(layer, prevalence)` and
  `distribute_virus_to_groups()` give a tool or a virus to a share of each
  group of a mixing layer (e.g., vaccination rates by school), what
  `distribute_tool_to_entities()` did for entities.

* A mixing layer's groups can be drawn afresh at the start of every run:
  `layer_mixing(name, groups = grouping_random(sizes, as_proportion))` draws
  groups of the given sizes at random, the draws `distribute_entity_randomly()`
  made for entities. Moving an agent between runs is then an error.

* `bubbles(ties = "complete")` no longer adds clique ties to a network layer
  ([epiworld#353](https://github.com/UofUEpiBio/epiworld/pull/353)). It adds a
  household layer named `layer` (a mixing layer with one group per household),
  and while the policy is in force each bubble is a group of it: households
  meet before and after the policy, bubbles while it lasts. How often a pair
  meets is a probability per day, set with the new arguments
  `household_contact_prob` and `bubble_contact_prob` (both `1` by default).
  `layer` now names that new layer, not a network layer. Results change.

* Entities are gone; groups live in mixing layers
  ([epiworld#349](https://github.com/UofUEpiBio/epiworld/pull/349)).
  `entity()`, `add_entity()`, `rm_entity()`, `get_entities()`,
  `load_agents_entities_ties()`, `add_entities_from_dataframe()`, the other
  entity functions, and `distribute_tool_to_entities()` and
  `distribute_virus_to_entities()` are defunct. Use `layer_mixing(name,
  groups, ...)` with a vector of groups or `grouping_random()`, read groups
  with `members_of()` and `get_group()`, and give tools and viruses to groups
  with `distribute_tool_to_groups()` and `distribute_virus_to_groups()`. The
  model summary no longer prints a number of entities.

* In `ModelSEIR()`, infected agents recover through the virus, so tools that
  enhance recovery now work, as in the other models. Results for a given seed
  change.

## Other changes

* Network layers are built about 10 times faster, with a third of the peak
  memory, from an edge list (`layer_network(name, graph_edgelist(...))`) and
  from `graph_bernoulli()` and `graph_sbm()`; `graph_smallworld()` is 20 to
  100 times faster on large populations
  ([epiworld#341](https://github.com/UofUEpiBio/epiworld/pull/341)). Seeded
  results are unchanged.

* A binomial draw with no trials or a zero probability returns 0 instead of
  drawing a Poisson with mean 0 (undefined behavior, an abort in debug builds
  of GCC 15) ([epiworld#350](https://github.com/UofUEpiBio/epiworld/pull/350)).

* `graph_bernoulli(0)` draws no ties; it gave an almost complete graph
  ([epiworld#343](https://github.com/UofUEpiBio/epiworld/pull/343)).

# epiworldR 0.19.0-0

Syncs the C++ core with epiworld 0.19.0 (commit c340f87).

## New features

* **Extensions in C++.** Code compiled against epiworldR can reach a model
  built in R with `epiworldR::as_model()` (in `<epiworldR/extension.h>`) and
  use the whole epiworld C++ API on it: global events, tools, viruses with
  their natural histories, layers, parameters. `cpp_source_epiworld()`
  compiles such code in a session; a package uses it with
  `LinkingTo: cpp11, epiworldR`. `as_model()` stops with an error if the code
  was built against another major version of epiworld than the installed
  epiworldR's. See `vignette("extending")`.

* The new generic `clone_epi()` creates an independent copy of an
  `epiworld_tool`, `epiworld_virus`, or `epiworld_model` (the assignment
  operator only copies the pointer). Copies keep their C++ type and settings,
  so, e.g., cloning a model's vaccine with `clone_epi(get_tool(model, 0))`
  gives another all-or-nothing vaccine with a different efficacy or
  distribution, which `tool()` cannot create. Once added to a model, copies of
  tools and viruses are recorded as new tools and viruses (with their own id
  and, for viruses, lineage).

* `clone_model()` is deprecated in favor of `clone_epi()`.

* Tools can now target specific viruses. New functions `add_target_tool()`,
  `set_targets_tool()`, `get_targets_tool()` and `clear_targets_tool()`
  restrict all of a tool's effects to the given viruses (e.g., a vaccine that
  only protects against measles), and `get_lineage_virus()` returns the id
  they use. Targets match a virus *lineage*, so a tool targeting a virus also
  acts on its mutations. By default a tool still acts on every virus, so
  existing models give the same results. See `?"tool-targets"`.

## Bug fixes

* Exposed agents no longer transmit in `ModelSEIR()` and `ModelSEIRD()`. The
  susceptible update of these network models took every neighbor carrying the
  virus as a source, Exposed ones included, unlike the other SEIR models
  (`ModelSEIRCONN()` and the mixing models) and the model documentation. Epidemics
  from these two models now start more slowly, and results for a given seed
  change.

* `load_agents_entities_ties()` ties now apply in every run. Before, they were
  applied in the first run only, so every replicate after the first in
  `run_multiple()` (and any second `run()`) ran without them.

* `add_virus()` now works on `ModelSIRMixing()`, `ModelSEIRMixing()`, and
  `ModelSEIRMixingQuarantine()`. Adding a virus to these models failed with
  `The virus "..." has no -init- state`, because only the other canonical
  models set the states of the virus being added.

* The model builder examples now exclude the states whose agents must not
  infect others from the susceptible update function. The SIR example (vignette
  and `?model_builder`) excluded none, so recovered agents, who keep the virus,
  kept transmitting (ever infected by day 30: 3,709 against 1,303 for
  `ModelSIR()`, in 10,000 agents). The SEIRD example excluded Recovered and
  Deceased but not Exposed (`exclude = c(3L, 4L)`); it now uses
  `c(1L, 3L, 4L)`. The model builder test uses `c(1L, 3L)`.

* `run_multiple()` now runs every simulation when OpenMP provides fewer
  threads than `nthreads` asks for (e.g., because of `OMP_THREAD_LIMIT`,
  `OMP_DYNAMIC`, or a call from inside another parallel region). Previously,
  the simulations assigned to the missing threads were silently skipped,
  although they were still counted. Results with the full set of threads are
  unchanged.

# epiworldR 0.18.0-0

Syncs the C++ core with epiworld 0.18.0.

## User-visible changes

* `ModelSIRMixing()`, `ModelSEIRMixing()` and `ModelSEIRMixingQuarantine()`
  no longer scan the whole population every day to find infected agents, so
  they are faster on large populations. Seeded results are unchanged.

# epiworldR 0.17.1-0

Syncs the C++ core with epiworld 0.17.1.

## New features

* New functions `set_transmission_mode()`, `get_transmission_mode()`,
  `get_last_transmission_mode()` and `get_transmission_kappa()` control how
  network models compute transmission each day. `"push"` has each infected
  agent add its infection odds to its susceptible neighbors, `"pull"` has
  each susceptible agent look at its infected neighbors, and `"auto"` (the
  default) picks the cheaper one each day. Both give the same distribution of
  infections but draw different random numbers, so `"pull"` reproduces the
  runs of epiworldR 0.15 and earlier. See `?"transmission-mode"`.

## User-visible changes

* The `"auto"` transmission mode picks the cheaper step more reliably around
  the peak of large outbreaks on heterogeneous networks, where it used to
  pull although pushing was cheaper. Its threshold `kappa` now defaults to
  0.5 (was 0.25). **Seeded results of network models can change**, since a
  different day-by-day choice draws different random numbers; the
  distribution of outcomes is the same.

* Pulling is slightly faster (about 5% on small-world networks).

# epiworldR 0.17.0-1

## User-visible changes

* The GeoPops vignette ("Using external network data: GeoPops synthetic
  populations") is now an article on the package website only, and its
  GeoPops extract is no longer installed with the package
  (`system.file("extdata", "geopops", package = "epiworldR")` is gone). The
  data now lives next to the article in the GitHub repository, under
  `vignettes/articles/geopops`. This keeps the package within CRAN's size
  limit.

## Internal changes

* Vignette figures are rendered at standard (1x) instead of retina (2x)
  resolution, and unused README images were removed from `man/figures`. Both
  reduce the package size.

# epiworldR 0.17.0-0

Syncs the C++ core with epiworld 0.17.0.

## New features

* `bubbles()` gains a `ties` argument that controls what being in a bubble
  together does to the contact network. `"existing"`, the default, keeps the
  previous behaviour: the bubble is only a transmission rule. `"complete"`
  also ties every pair of agents sharing a bubble while the policy is in
  force, so households become complete and merged households meet in full.
  The ties are withdrawn when the bubbles are redrawn, when the policy lifts,
  and on the last day of the run, so a run always leaves the network as it
  found it. `"complete"` requires an undirected network. See the updated
  "Social bubbles" vignette for an example.

## User-visible changes

* **Directed networks are now directed.** Networks built with
  `agents_from_edgelist(..., directed = TRUE)` or
  `agents_smallworld(..., d = TRUE)` were silently made undirected. A tie
  `source -> target` is now kept by the source only: `target` is one of
  `source`'s neighbors, and since agents are exposed to their own neighbors,
  `target` can infect `source` but not the reverse. `get_network()` now
  returns the ties as given. **Results change for directed networks**;
  undirected networks give the same results as before.

* Directed networks no longer use the queuing system, so large directed
  networks may run slower.

* `agents_from_edgelist()` builds the network about 10 times faster (under
  20 ms instead of about 150 ms for 100,000 agents with 10 ties each).
  `agents_smallworld()` and `agents_sbm()` are somewhat faster too. The
  networks, and so the results for a given seed, are unchanged.

## Bug fixes

* Rebuilding a model's network (e.g., calling `agents_smallworld()` again)
  after `run_multiple()` now takes effect. Before, the next run restored the
  network backed up by `run_multiple()`, population size included.

# epiworldR 0.16.1-0

Syncs the C++ core with epiworld 0.16.1.

## User-visible changes

* Network models (`ModelSIR()`, `ModelSIS()`, `ModelSISD()`, `ModelSIRD()`,
  `ModelSEIR()`, `ModelSEIRD()`, and models built with
  `update_fun_susceptible()`) now simulate transmission faster.
  At each step, the model either has infected agents push infection to
  their neighbors or has susceptible agents pull it from theirs, whichever
  is cheaper. Both give the same distribution of outcomes.

* **Results for a given seed change** in those models, and wherever the
  random distribution functions below are used. Only the random draws
  change; the model's behaviour does not.

## Bug fixes

* `distribute_tool_to_set()` and `distribute_virus_to_set()` no longer take
  time quadratic in the number of agents: the set of IDs was copied every
  time an agent received the tool or virus. Protecting 24,000 of 100,000
  agents went from about 0.75 seconds to a few milliseconds.

* `distribute_tool_randomly()` with `agents_ids` now picks agents from that
  set. It used to pick among the first `length(agents_ids)` agents of the
  model instead.

* `distribute_tool_randomly()`, `distribute_virus_randomly()`,
  `distribute_tool_to_entities()` and `distribute_virus_to_entities()` now
  pick every candidate with the same probability. The last candidate was
  never picked for the first recipient, and the one before it was picked
  twice as often.

* A transition or contact with probability exactly 1 now always happens.
  Before, the last option was chosen instead, so a death probability of 1
  could end in recovery.

* `get_hist_tool()` now labels the `tool` column with the model's tool names.
  It previously used the virus names instead, and could read past the end of
  the name list (undefined behaviour) when a model had more tools than
  viruses.

# epiworldR 0.15.1-1

## User-visible changes

* Updated LFMCMC vignette example parameters for improved reliability. Users
  should be aware that LFMCMC results are sensitive to parameter choices, and
  incorporating informative priors is strongly recommended for real analyses.

# epiworldR 0.15.1-0

## User-visible changes

* The new function `bubbles()` implements social-bubble contact restrictions on
  network models, with the household- and peer-based rules used during COVID-19
  (see the "Social bubbles on a small-world network" vignette). How leaky the
  bubbles are is held in a model parameter (`"Bubble transmission factor"` by
  default), which scales transmission along out-of-bubble contacts and can be
  read with `get_param()` and changed with `set_param()` at any point.
  Each copy of a model keeps its own bubbles, so replicates run on any number
  of threads. `sample_household_sizes()` draws household sizes to go with it.

* New vignette, "Using external network data: GeoPops synthetic populations",
  showing how to bring an externally-generated population and its contact
  networks into a model with `agents_from_edgelist()`, and how to give
  transmission a weekday/weekend rhythm with the global events module. It comes
  with a small extract of a GeoPops synthetic population in
  `system.file("extdata", "geopops", package = "epiworldR")`.

* The new functions `get_contact_matrix()` and `set_contact_matrix()` allow users to access contact matrices in mixing models.

* Saved `run_multiple()` results now have documented plotting support, including transition-matrix diagrams through `plot_multiple_transition()`.

* The new helper `compute_ts_ci_area()` computes polygon and median-line data for plotting uncertainty intervals in time series.

* `draw_mermaid()` is now documented with the model-diagram helpers and consistently returns an `epiworld_diagram` object.

## Bugs

* The `ModelSEIRMixingQuarantine` model was not officially tracking hospitalizations. This means that using the saver to extract hospitalizations would return zero.

* Using `globalevent_fun()` with `run_multiple(..., nthreads > 1)` was not compatible because R is not thread-safe. `run_multiple()` now warns the user and automatically switches to `nthreads = 1`.


# epiworldR 0.15.0-0

* Updates to epiworld C++ 0.15.0.

## User-visible changes

* The `ModelSEIRMixingQuarantine` now features a single hospitalization state instead of two. The model now assumes that hospitalized individuals are detected immediately and trigger the quarantine process.

* The package now includes the function `agents_sbm()`, which implements the Stochastic-Block Model by Batahelj and Brandes (2005).

* The mixing models--`ModelSEIRMixing()`, `ModelSIRMixing()`, and `ModelSEIRMixingQuarantine()`--lost the `contact_rate` parameter in favor of a more flexible model: instead of using mixing matrices (row-stochastic), the model now uses a contact matrix, which allows groups to have different contact rates.

* New model builder functions `Model()`, `add_state()`,`update_fun_susceptible()`, and `update_fun_rate()` expose a new approach to build models in the package. Using these functions, users can create models from zero (to hero!). The package includes a new vignette demonstrating its usage.

* The new function `compute_reproduction_number()` provides a way to estimate either the basic or the effective reproductive number. This is most useful for mixing models.


## Internal changes

* Fixes a bug in how `GlobalEvent`s polymorphism is implemented in the core library.

* Removed the `measles`-related headers (were unused by this package).

* Introduced an optimization for accelerating binomial draws based on Le Cam's inequality. The function defaults to poisson draws (faster) in case of rare events.


# epiworldR 0.14.0.0

* The way `seed` is passed to `run()` and `run_multiple()` has been modified to ensure comparability with the C++ version. Now, a random seed number is drawn only if seed is not specified.


## Internal changes

* ([epiworld#189](https://github.com/UofUEpiBio/epiworld/pull/189)) Addressing memory access issues that arise when calling `run_multiple` using OpenMP. The latest version reduces usage of points (including smart) to make the code more reliable. No penalties on its performance are expected.

* Switch vignette building engine to `quarto`.


# epiworldR 0.13.0.0

No significant changes on the user side.

## Internal changes

* ([epiworld#169](https://github.com/UofUEpiBio/epiworld/pull/169)) The `Entities` system was still causing issues. The system was refactored to use indices instead without any pointers.

* (same issue) The system completely avoids binding via pointers (with the exception of `DataBase`). This provides a cleaner API reducing issues related to memory/address problems. `Model::clone_ptr` now returns smart pointers instead.

* ([epiworld#163](https://github.com/UofUEpiBio/epiworld/issues/163)) Changed the main engine for Pseudo Random Number Generation to xorshiro\*\* (more in this [website](https://prng.di.unimi.it/) and this [paper](https://dl.acm.org/doi/10.1145/3460772) by Blackman and Vigna). This change makes random number generation significantly faster (twice as much, compared to Mersenne Twister).


# epiworldR 0.12.0.0

## Bug fixes

* Updates to `epiworld` version 0.12.0, including a patch to the `ModelSEIRMixingQuarantine` model. It was underestimating the outbreak size. This is a similar issue detected in the collection of the measles models.

* The `ModelSEIRMixingQuarantine` gained a couple of extra checks for validating the inputs.

## Internal changes

* Simplified build configuration to comply with CRAN policies: removed custom
  `configure` script, using R's built-in OpenMP settings
  (`$(SHLIB_OPENMP_CXXFLAGS)`) and specifying C++17 via `CXX_STD` in Makevars
  and `SystemRequirements` in DESCRIPTION.

* Changing how `Entities` are managed in the system, moved away from using pointers and instead use `reference_wrapper`.


# epiworldR 0.11.2.0

* Updates to `epiworld` version 0.11.2 including minor patches to avoid warnings and notes from clang.

## Bug Fixes

These changes will be reflected in the `measles` R package (so no changes for the `epiworldR` package):

* The measles school model was not including the number of recovered agents in the population that it could sample from, which resulted in a minor overestimation of the outbreak size (about 5 to 10 percent).

* The measles mixing models were assuming the number of available agents did not change when sampling contacts. This has been corrected. Outbreak sizes are now expected to be larger on average.


# epiworldR 0.11.0.1

* Minor release fixing errors in tests in some OSs (reported by CRAN).


# epiworldR 0.11.0.0

## New Features

* New distribution functions `distribute_virus_to_entities()` and `distribute_tool_to_entities()` that allow distributing viruses and tools to agents based on their entity membership (new in epiworld 0.11.0).

* New function `add_entities_from_dataframe()` that allows adding multiple entities to a model based on a data.frame (wrapper around `add_entity()`).

* New functions `get_outbreak_size()` and `get_active_cases()` allow extracting timeseries of the outbreak size and number of active cases (individuals with a virus) (new in epiworld 0.11.0).

* New function `get_hospitalizations()` that allows extracting timeseries of hospitalizations from the model results (new in epiworld 0.11.0).

## Bug Fixes

* The saver was not correctly saving the history of tools and viruses when using `virus_hist` and `tools_hist`, respectively. This has been fixed (new in epiworld 0.11.0).

## Breaking Changes

* **Measles models have been removed from epiworldR**. The measles-specific models (`ModelMeaslesSchool`, `ModelMeaslesMixing`, `ModelMeaslesMixingRiskQuarantine`, and the deprecated `ModelMeaslesQuarantine`) have been moved to a separate package. Users who need measles models should install the [`measles`](https://github.com/UofUEpiBio/measles) package.


# epiworldR 0.10.0.0

## New Features

* New model `ModelMeaslesMixingRiskQuarantine` that implements a measles model with mixing, risk-based contacts, and quarantine has been added. This is part of a joint effort with our partners at the Utah Department of Health and Human Services (DHHS).

* Added `print` and `plot` methods for `epiworld_diagram` objects. This allows easy visualization of model diagrams generated with `DiagrammeR`.

## Improvements

* The function `run_multiple_get_results()` has two new arguments: `freader` and `...`, which allows the user to specify a custom function to read the results of each simulation (e.g., `data.table::fread`).

## Bug Fixes

* The rewiring algorithm was not changing the edges, but only the weights of the edges. This has been fixed in epiworld 0.9.4.

* The saver associated with `tools_hist` had a bug that caused it to not save the history of tools correctly. This has been fixed in epiworld 0.10.0. This was detected during work with @margowheatley and @AliseMendoza.

## Misc

* The `ModelMeaslesQuarantine` model has been updated to warn the user if the deprecated parameter `vax_improved_recovery` is used. This parameter is no longer used and has been removed.

* Various legacy C++ files have been removed from the `inst/include/epiworld` folder.

* We now include model diagrams in the documentation of each model (new feature of `epiworld` 0.10.0).

* Various improvements to the documentation of the package and models.


# epiworldR 0.9.1.0

## Improvements

* The C++ library has been updated to version 0.9.1, which includes several speed improvements. Some preliminary tests show x10 speedups.

* New model `ModelSEIRMixingQuarantine` that implements a SEIR model with quarantine and mixing has been added.

## Other changes

* The Model `ModelMeaslesQuarantine` has been deprecated in favor of `ModelMeaslesSchool` (change of name).


# epiworldR 0.8.3.0 (CRAN)

## Improvements

* epiworld was storing empty entries in the transition matrix. This was making reading the saved data significantly slower.

## Bug Fixes

* The `run_multiple()` function was failing to correctly backup the agents' edgelist in the case of network models. This was due to a bug in the C++ library that was not correctly copying the edgelist. This has been fixed.

* When multiple transitions happened in a single step, e.g., I->E->S, the model was only recording E->S, but not I->S (which is the correct).


# epiworldR 0.8.2.0

## Changes

* In the `ModelMeaslesQuarantine` model, isolated individuals now have a different parameter for the number of days in isolation. Previously, the same parameter was used for both isolated and quarantined individuals. The new parameter is `isolation_period`.

* The `ModelMeaslesQuarantine` model changed a couple of parameter names to improve consistency. We also improved the documentation of the model.

* The mixing models were using the wrong sampling scheme for the contact event between agents. The new implementation allows using the regular basic reproductive number calculation for its calibration.

* The functions `distribute_(virus|tool)_to_set` now have an additional argument that allows restricting the set of agents.

## Other Changes

* Added more tests to the `ModelMeaslesQuarantine` model, as well as to the `set_distribution*`, `distribute_*`, and `get_agents_states` functions.

* A large overhaul memory management was performed (C++ side), decreasing the memory footprint by one order of magnitude in some cases.


# epiworldR 0.8.1.0

## New Features

* Adds the `ModelMeaslesQuarantine` model, which implements a
  measles model with quarantine.

* Adds the capability of generating model diagrams using `mermaid` through the `draw_mermaid()` model function and the `ModelDiagram` set of functions.

## Enhancements

* Adds an advanced usage vignette.

* Adds more extensive input parameter checks during model creation.

## Bug Fixes

* Fixes an error in the index case calculation of the Rt function. Getting the Rt was not recovering the index cases with no transmissions.

# epiworldR 0.6.1.0

* Updates to reflect changes in the `epiworld` C++ library (mostly bug fixes)

* Package now requires R version >=4.1.0, because it uses the pipe `|>`


# epiworldR 0.6.0.0

* The package now includes the `LFMCMC` module that implements
  the likelihood-free Markov Chain Monte Carlo algorithm. This
  module is used to estimate the parameters of the models.

* The new function `add_param()` allows the user to add parameters
  to the model.

* The new function `rm_globalevent()` allows the user to remove
  global events from the model.

* The function `today()` returns the current day (step) of the
  simulation.

* We changed the versioning system. To allow the R package to increase
  version number while preserving epiworld (C++) versioning, we added a fourth
  number that indicates R-only patches (similar to RcppArmadillo).


# epiworldR 0.3-2

* Starting version 0.3-0, `epiworldR` is versioned using the same version as the C++ library, `epiworld`.

* Adds the new mixing models `ModelSIRMixing` and `ModelSEIRMixing`.

* Ports the `Entity` class. Entities are used to group agents within a model.

* Refactors `add_tool`, `add_virus`, and `add_entity` simplifying syntax. Now,
  these functions only receive the model and object. Prevalence is
  specified in the object itself. `add_tool_n` and `add_virus_n` are now
  deprecated.

* `globalaction_*` are now defunct. Use `globalevent_*` instead.

* New functions to specify how viruses, tools, and entities are distributed
  among agents: `distribute_viruses`, `distribute_tools`, and `distribute_entities`.


# epiworldR 0.1-0

* Force model to update agents' states when running a simulation.
  This was causing issues when calling `run_multiple()` after a single
  call of `run()`. Reported on [14](https://github.com/UofUEpiBio/epiworldR/issues/14).


# epiworldR 0.0-4

* Added missing checks of tool class when adding a model with `add_too_n`.

* Various small improvements.


# epiworldR 0.0-3

* Added the following models: `ModelSEIRD`, `ModelSEIRDCONN`, `ModelSIRD`, `ModelSIRDCONN`, and `ModelSISD`.

* Fixed a bug reported on issue [6](https://github.com/UofUEpiBio/epiworldR/issues/6).


# epiworldR 0.0-2

* Added a `NEWS.md` file to track changes to the package.

* Fixed bug reported by CRAN about reference to nullptr.

* Renamed arguments across Models in favor of consistency.

* Figures now show virus/tool name instead of id.

* Fixed bug in `run_multiple` and added more tests (C++).

* Redid autoconf and Makevars using RcppArmadillo as a template for checking for OpenMP.
