#' Contact layers
#'
#' Who meets whom in a model comes from its contact layers. A network layer
#' holds ties between agents; a mixing layer ([layer_mixing()]) draws
#' contacts by group, with a contact matrix or a contact probability within
#' groups. Models (e.g., [ModelSIR()]) start with no layers: add one with
#' `add_layer()`. A model can have several layers, and its susceptible agents
#' are exposed to the infectious agents of every one of them, in one draw:
#' e.g., a household layer added to a model with a community contact matrix
#' transmits alongside it.
#'
#' @param name String. Name of the layer (unique within a model). In
#' `get_layer()`, the layer's id also works (layers are numbered from 0 in the
#' order they were added, as in the `layer` column of [get_transmissions()]).
#' @param param String. In `set_weight()`, the name of the model parameter
#' holding the layer's weight; in `rewire_degseq()`, the name of the model
#' parameter holding the proportion of ties rewired at the end of each step.
#' @param disease Character scalar. A disease that spreads through the layer,
#' by name (see [get_diseases()]).
#' @param graph Either a network generator (`graph_smallworld()`,
#' `graph_bernoulli()`, `graph_sbm()`), which draws a new network at the start
#' of every run and replicate, or a fixed network (`graph_edgelist()`).
#' @param model Model object of class [epiworld_model].
#' @param layer Layer object of class `epiworld_layer`.
#' @param status Character scalar. A status name from [get_statuses()].
#' @param k Integer. Number of ties per agent in the ring lattice of the small
#' world network.
#' @param p Double. In `graph_smallworld()`, the probability of rewiring a tie;
#' in `graph_bernoulli()`, the probability of each tie.
#' @param directed Logical scalar. Whether the network is directed. In a
#' directed network, a tie `source -> target` is kept by the source only:
#' `target` is one of `source`'s contacts, but not the reverse. Since agents
#' are exposed to their own contacts, `target` can infect `source`, not the
#' other way around. To model "`i` infects `j`", give the tie as `j -> i`.
#' @param block_sizes Integer vector with the size of each block of the
#' stochastic block model (SBM). They must add up to the population size.
#' @param mixing_matrix Numeric matrix with the probability of a tie between
#' (and within) blocks of the SBM.
#' @param source,target Integer vectors with the ends of each tie (agent ids
#' start at 0).
#' @param size Integer. Number of agents in the network (must match the
#' population size of the model it is added to).
#' @param rewiring A rewiring function from `rewire_degseq()`.
#' @param i,j Integer. Ids of the agents at the ends of the tie (starting at 0).
#' @param max_contacts Integer. Number of contacts the log keeps per agent
#' (the most recent ones).
#' @param days Logical vector. In `set_schedule()`, whether the layer has
#' contacts on each day of a cycle that repeats (day 1 is the first entry).
#' @param day Integer. A day of the run (the first day is 1).
#'
#' @details
#' A layer object shares its layer with the model it is added to, so editing
#' it (e.g., with `add_edge()`) edits the model's layer. An edit made while
#' the model runs lasts for that run only; an edit made between runs is kept.
#'
#' Every kind of layer supports participation settings, a weight and disease
#' targets.
#' - `exclude_status()` takes agents in the named status out of this layer
#' only: they neither sample its contacts nor are sampled through it. Other
#' layers still include them. Set exclusions between runs; calling it during
#' a run is an error. An unknown status name is an error when the run starts.
#' `get_excluded_statuses()` returns the excluded names.
#' - `close_layer()` stops all contacts through the layer: it logs no contacts
#' and transmits nothing. Closing between runs keeps it closed in every run
#' until `reopen_layer()` is called. Closing during a run (for example, in a
#' global event) takes effect from the next day and lasts for that run only.
#' Reopening follows the same timing. `is_layer_closed()` reports whether the
#' layer has no contacts today: closed, or off its schedule.
#' - `set_schedule()` makes the layer sample contacts on some days only: `days`
#' repeats, day `d` using `days[(d - 1) %% length(days) + 1]`, so
#' `c(rep(TRUE, 5), FALSE, FALSE)` is weekdays, with day 1 a Monday. A day off
#' the schedule is a day without contacts in the layer, as a closure is. The
#' schedule is a setting: it lasts across runs and is set between runs.
#' `clear_schedule()` removes it, `has_schedule()` says whether there is one,
#' and `is_scheduled()` whether the layer is on its schedule on a given day.
#' - `set_weight()` ties the layer's weight to a model parameter (add it with
#' [add_param()]). The hazard of an infection through the layer's contacts,
#' `-log(1 - p)`, is multiplied by the weight, so a contact of probability `p`
#' counts as `1 - (1 - p)^weight`: 0 turns the layer off, 1 changes nothing, 2
#' is two independent exposures, and a layer without a weight has weight 1.
#' - Who takes part is also set by the virus: a stage's contact weight
#' ([set_contact()]) takes its agents out of the layers (0) or thins their
#' contacts (a fraction, or a model parameter); a thinned contact is not
#' logged by the tracing below.
#' - `add_target_layer()` restricts the layer to some diseases, by name (see
#' [get_diseases()]), as [add_target_tool()] does for tools; the names are
#' checked when the model runs. A layer without targets spreads every disease.
#' `get_targets_layer()` returns them.
#' - `enable_tracing()` makes the layer log the contacts it samples: each
#' contact of an infectious agent (the source) with another agent, with the
#' day. The log starts empty at every run and keeps the last `max_contacts`
#' contacts of each source. Tracing is off by default; once turned on (or off
#' with `disable_tracing()`) it lasts across runs.
#'
#' @return
#' - `layer_network()` returns a network layer, of class
#' `epiworld_layer_network`.
#' - `add_layer()` returns the model invisibly.
#' - `get_layer()` returns the layer of the model with that name.
#' - The `graph_*()` functions return a network generator (class
#' `epiworld_generator`), and `graph_edgelist()` a fixed network (class
#' `epiworld_graph`).
#' - `rewire_degseq()` returns a rewiring function (class
#' `epiworld_rewiring`), which `set_rewiring()` gives to a network layer
#' (returned invisibly).
#' - `add_edge()` and `rm_edge()` return (invisibly) whether the network
#' changed; `has_edge()` whether the tie exists.
#' - `set_weight()`, `add_target_layer()`, `enable_tracing()` and
#' `disable_tracing()` return the layer (invisibly).
#' - `is_tracing()` returns whether the layer keeps a log.
#' - `set_schedule()` and `clear_schedule()` return the layer invisibly;
#' `has_schedule()` and `is_scheduled()` return a logical scalar.
#' - `exclude_status()`, `close_layer()` and `reopen_layer()` return the layer
#' invisibly. `get_excluded_statuses()` returns a character vector (empty when
#' no statuses are excluded); `is_layer_closed()` returns a logical scalar.
#' - `get_tracing()` returns the log of the last run as a data frame (columns
#' `source`, `contact` and `day`; agent ids start at 0). It is an error to
#' call it on a layer that is not traced.
#' - `get_edgelist()` returns a data frame with the ties of a network layer
#' (columns `from` and `to`).
#' @examples
#' sir <- ModelSIR(
#'   name = "COVID-19", n = 1000, prevalence = 0.01,
#'   transmission_prob = 0.9, recovery_rate = 0.1
#' )
#'
#' # A small-world network, drawn again at every run
#' contacts <- layer_network("contacts", graph_smallworld(k = 5, p = .01))
#' add_layer(sir, contacts)
#'
#' # Log the contacts sampled through the layer
#' enable_tracing(contacts, max_contacts = 50)
#'
#' run(sir, ndays = 100, seed = 1912)
#' head(get_edgelist(contacts))
#' head(get_tracing(contacts))
#'
#' # A fixed network, from an edgelist
#' set.seed(333)
#' g <- matrix(runif(1000^2) < .01, nrow = 1000)
#' diag(g) <- FALSE
#' el <- which(g, arr.ind = TRUE) - 1L
#'
#' sir2 <- ModelSIR("COVID-19", 1000, .01, .8, .3)
#' add_layer(
#'   sir2,
#'   layer_network("contacts", graph_edgelist(el[, 1], el[, 2], 1000, TRUE))
#' )
#' run(sir2, 50)
#' @name contact-layers
#' @concept contact-layers
NULL

new_layer <- function(ptr, kind) {
  structure(ptr, class = c(paste0("epiworld_layer_", kind), "epiworld_layer"))
}

stopifnot_layer <- function(layer, kind = NULL) {

  if (inherits(layer, "epiworld_model"))
    stop(
      "This function takes a layer, not a model. Retrieve the layer with ",
      "get_layer(model, name).",
      call. = FALSE
    )

  cls <- if (is.null(kind)) "epiworld_layer" else
    paste0("epiworld_layer_", kind)

  if (!inherits(layer, cls))
    stop(
      "The -layer- object must be of class '", cls, "'. The object passed ",
      "to the function is of class(es): ", paste(class(layer), collapse = ", "),
      call. = FALSE
    )

}

#' @export
#' @rdname contact-layers
layer_network <- function(name, graph) {

  stopifnot_string(name)

  ptr <- if (inherits(graph, "epiworld_generator")) {
    layer_network_generator_cpp(name, graph)
  } else if (inherits(graph, "epiworld_graph")) {
    layer_network_graph_cpp(name, graph)
  } else {
    stop(
      "-graph- must be a network generator (e.g., graph_smallworld()) or a ",
      "fixed network (graph_edgelist())."
    )
  }

  new_layer(ptr, "network")

}

#' @export
#' @rdname contact-layers
add_layer <- function(model, layer) {
  stopifnot_model(model)
  stopifnot_layer(layer)
  add_layer_cpp(model, layer)
  if (uses_r(layer))
    attr(model, "single_threaded") <- TRUE
  invisible(model)
}

#' @export
#' @rdname contact-layers
get_layer <- function(model, name) {

  stopifnot_model(model)
  if (is.numeric(name)) stopifnot_int(name, lb = 0) else stopifnot_string(name)

  # The layer belongs to the model, which the attribute keeps alive
  ptr <- get_layer_cpp(model, name)
  attr(ptr, "model") <- model
  new_layer(ptr, get_layer_kind_cpp(ptr))

}

#' @export
print.epiworld_layer <- function(x, ...) {
  cat(sprintf(
    "Contact layer '%s' (%s)\n",
    get_layer_name_cpp(x),
    sub("epiworld_layer_", "", class(x)[1L])
  ))
  invisible(x)
}

#' @export
#' @rdname contact-layers
graph_smallworld <- function(k, p, directed = FALSE) {
  stopifnot_int(k)
  stopifnot_double(p, lb = 0, ub = 1)
  stopifnot_bool(directed)
  structure(
    graph_smallworld_cpp(k, p, directed),
    class = "epiworld_generator"
  )
}

#' @export
#' @rdname contact-layers
graph_bernoulli <- function(p, directed = FALSE) {
  stopifnot_double(p, lb = 0, ub = 1)
  stopifnot_bool(directed)
  structure(graph_bernoulli_cpp(p, directed), class = "epiworld_generator")
}

#' @export
#' @rdname contact-layers
graph_sbm <- function(block_sizes, mixing_matrix) {

  stopifnot_numvector(block_sizes)
  stopifany_na(mixing_matrix)
  if (any(block_sizes < 0))
    stop("-block_sizes- must be non-negative.")

  structure(
    graph_sbm_cpp(
      as.integer(block_sizes),
      as.vector(mixing_matrix),
      row_major = FALSE
    ),
    class = "epiworld_generator"
  )

}

#' @export
#' @rdname contact-layers
graph_edgelist <- function(source, target, size, directed = FALSE) {
  stopifnot_int(size)
  stopifnot_bool(directed)
  structure(
    graph_edgelist_cpp(
      as.integer(source),
      as.integer(target),
      size,
      directed
    ),
    class = "epiworld_graph"
  )
}

#' @export
#' @rdname contact-layers
rewire_degseq <- function(param) {
  stopifnot_string(param)
  structure(rewire_degseq_cpp(param), class = "epiworld_rewiring")
}

#' @export
#' @rdname contact-layers
set_rewiring <- function(layer, rewiring) {
  stopifnot_layer(layer, "network")
  if (!inherits(rewiring, "epiworld_rewiring"))
    stop("-rewiring- must come from rewire_degseq().")
  set_rewiring_cpp(layer, rewiring)
  invisible(layer)
}

#' @export
#' @rdname contact-layers
add_edge <- function(layer, i, j) {
  stopifnot_layer(layer, "network")
  invisible(add_edge_cpp(layer, i, j))
}

#' @export
#' @rdname contact-layers
rm_edge <- function(layer, i, j) {
  stopifnot_layer(layer, "network")
  invisible(rm_edge_cpp(layer, i, j))
}

#' @export
#' @rdname contact-layers
has_edge <- function(layer, i, j) {
  stopifnot_layer(layer, "network")
  has_edge_cpp(layer, i, j)
}

#' @export
#' @rdname contact-layers
get_edgelist <- function(layer) {
  stopifnot_layer(layer, "network")
  get_edgelist_cpp(layer)
}

#' @export
#' @rdname contact-layers
set_weight <- function(layer, param) {
  stopifnot_layer(layer)
  stopifnot_string(param)
  invisible(set_weight_cpp(layer, param))
}

#' @export
#' @rdname contact-layers
add_target_layer <- function(layer, disease) {

  stopifnot_layer(layer)
  stopifnot_string(disease)
  invisible(add_target_layer_cpp(layer, disease))

}

#' @export
#' @rdname contact-layers
get_targets_layer <- function(layer) {
  stopifnot_layer(layer)
  get_targets_layer_cpp(layer)
}

#' @export
#' @rdname contact-layers
exclude_status <- function(layer, status) {
  stopifnot_layer(layer)
  if (!is.character(status) || length(status) != 1L || is.na(status))
    stop("-status- must be a status name (a character scalar).", call. = FALSE)
  exclude_status_cpp(layer, status)
  invisible(layer)
}

#' @export
#' @rdname contact-layers
get_excluded_statuses <- function(layer) {
  stopifnot_layer(layer)
  get_excluded_statuses_cpp(layer)
}

#' @export
#' @rdname contact-layers
close_layer <- function(layer) {
  stopifnot_layer(layer)
  close_layer_cpp(layer)
  invisible(layer)
}

#' @export
#' @rdname contact-layers
reopen_layer <- function(layer) {
  stopifnot_layer(layer)
  reopen_layer_cpp(layer)
  invisible(layer)
}

#' @export
#' @rdname contact-layers
is_layer_closed <- function(layer) {
  stopifnot_layer(layer)
  is_layer_closed_cpp(layer)
}

#' @export
#' @rdname contact-layers
set_schedule <- function(layer, days) {
  stopifnot_layer(layer)
  if (!is.logical(days) || !length(days) || anyNA(days))
    stop("-days- must be a logical vector with no NA values.", call. = FALSE)
  invisible(set_schedule_cpp(layer, days))
}

#' @export
#' @rdname contact-layers
clear_schedule <- function(layer) {
  stopifnot_layer(layer)
  invisible(clear_schedule_cpp(layer))
}

#' @export
#' @rdname contact-layers
has_schedule <- function(layer) {
  stopifnot_layer(layer)
  has_schedule_cpp(layer)
}

#' @export
#' @rdname contact-layers
is_scheduled <- function(layer, day) {
  stopifnot_layer(layer)
  stopifnot_int(day, lb = 1)
  is_scheduled_cpp(layer, as.integer(day))
}

#' @export
#' @rdname contact-layers
enable_tracing <- function(layer, max_contacts = 200L) {
  stopifnot_layer(layer)
  stopifnot_int(max_contacts, lb = 1)
  invisible(enable_tracing_cpp(layer, max_contacts))
}

#' @export
#' @rdname contact-layers
disable_tracing <- function(layer) {
  stopifnot_layer(layer)
  invisible(disable_tracing_cpp(layer))
}

#' @export
#' @rdname contact-layers
is_tracing <- function(layer) {
  stopifnot_layer(layer)
  is_tracing_cpp(layer)
}

#' @export
#' @rdname contact-layers
get_tracing <- function(layer) {
  stopifnot_layer(layer)
  get_tracing_cpp(layer)
}
