#include "cpp11.hpp"
#include "cpp11/external_pointer.hpp"
#include "epiworld-common.h"

using namespace epiworld;
using namespace cpp11;

[[cpp11::register]]
std::string epiworld_cpp_version_cpp()
{
    return epiworld_version();
}

[[cpp11::register]]
SEXP print_cpp(SEXP m, bool lite) {

  external_pointer<Model<>> ptr(m);
  ptr->print(lite);

  return m;

}

[[cpp11::register]]
SEXP run_cpp(SEXP m, int ndays, int seed) {

  external_pointer<Model<>> ptr(m);
  ptr->run(ndays, seed);

  return m;

}

typedef std::function<void(size_t,Model<>*)> funptr;

[[cpp11::register]]
SEXP make_saver_cpp(
  std::string fn,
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
) {

  funptr* saver = new funptr(make_save_run<int>(
    fn,
    total_hist,
    virus_info,
    virus_hist,
    tool_info,
    tool_hist,
    transmission,
    transition,
    reproductive,
    generation,
    active_cases,
    outbreak_size,
    hospitalizations
  ));

  external_pointer<funptr> sav_ptr(saver);

  return sav_ptr;

}

[[cpp11::register]]
SEXP run_multiple_cpp(
    SEXP m,
    int ndays,
    int nsims,
    int seed,
    SEXP saver,
    bool reset,
    bool verbose,
    int nthreads
) {

  external_pointer<Model<>> ptr(m);
  external_pointer<funptr> sav_ptr(saver);

  ptr->run_multiple(
    static_cast< epiworld_fast_uint >(ndays),
    static_cast< epiworld_fast_uint >(nsims),
    seed,
    *sav_ptr,
    reset,
    verbose,
    nthreads
  );

  return m;

}

[[cpp11::register]]
SEXP queuing_on_cpp(
    SEXP model
) {

  external_pointer<Model<>> ptr(model);
  ptr->queuing_on();
  return model;

}

[[cpp11::register]]
SEXP queuing_off_cpp(
    SEXP model
) {

  external_pointer<Model<>> ptr(model);
  ptr->queuing_off();
  return model;

}

[[cpp11::register]]
SEXP set_transmission_mode_cpp(SEXP model, std::string mode, double kappa) {

  external_pointer<Model<>> ptr(model);
  ptr->set_transmission_mode(mode, kappa);
  return model;

}

static std::string transmission_mode_str(TransmissionMode mode) {

  switch (mode) {
    case TransmissionMode::push:
      return "push";
    case TransmissionMode::pull:
      return "pull";
    default:
      return "auto";
  }

}

[[cpp11::register]]
std::string get_transmission_mode_cpp(SEXP model) {
  external_pointer<Model<>> ptr(model);
  return transmission_mode_str(ptr->get_transmission_mode());
}

[[cpp11::register]]
std::string get_last_transmission_mode_cpp(SEXP model) {
  external_pointer<Model<>> ptr(model);
  return transmission_mode_str(ptr->get_last_transmission_mode());
}

[[cpp11::register]]
double get_transmission_kappa_cpp(SEXP model) {
  external_pointer<Model<>> ptr(model);
  return ptr->get_transmission_kappa();
}

[[cpp11::register]]
double default_transmission_kappa_cpp() {
  return EPI_DEFAULT_TRANSMISSION_KAPPA;
}

[[cpp11::register]]
double get_param_cpp(SEXP model, std::string pname) {
  external_pointer<Model<>> ptr(model);
  return static_cast<double>(ptr->get_param(pname));
}

[[cpp11::register]]
SEXP set_param_cpp(SEXP model, std::string pname, double val) {

  external_pointer<Model<>> ptr(model);
  ptr->set_param(pname, val);

  return model;
}

[[cpp11::register]]
SEXP add_param_cpp(SEXP model, std::string pname, double val) {

  external_pointer<Model<>> ptr(model);
  ptr->add_param(val, pname);

  return model;
}

[[cpp11::register]]
SEXP set_name_cpp(SEXP model, std::string mname) {
  external_pointer<Model<>> ptr(model);
  ptr->set_name(mname);
  return model;
}

[[cpp11::register]]
std::string get_name_cpp(SEXP model) {
  external_pointer<Model<>> ptr(model);
  return ptr->get_name();
}

[[cpp11::register]]
strings get_states_cpp(
    SEXP model
) {

  external_pointer<Model<>> ptr(model);
  return writable::strings(ptr->get_states());

}

[[cpp11::register]]
SEXP verbose_on_cpp(SEXP model) {

  external_pointer<Model<>> ptr(model);
  ptr->verbose_on();
  return model;

}

[[cpp11::register]]
SEXP verbose_off_cpp(SEXP model) {

  external_pointer<Model<>> ptr(model);
  ptr->verbose_off();
  return model;

}

[[cpp11::register]]
int get_n_viruses_cpp(SEXP model) {

  external_pointer<Model<>> ptr(model);
  return static_cast<int>(ptr->get_n_viruses());

}

[[cpp11::register]]
int get_n_tools_cpp(SEXP model) {

  external_pointer<Model<>> ptr(model);
  return static_cast<int>(ptr->get_n_tools());

}

[[cpp11::register]]
int get_ndays_cpp(SEXP model) {

  external_pointer<Model<>> ptr(model);
  return static_cast<int>(ptr->get_ndays());

}

[[cpp11::register]]
int today_cpp(SEXP model) {

  external_pointer<Model<>> ptr(model);
  return static_cast<int>(ptr->today());

}

[[cpp11::register]]
int get_n_replicates_cpp(SEXP model) {

  external_pointer<Model<>> ptr(model);
  return static_cast<int>(ptr->get_n_replicates());

}

[[cpp11::register]]
int size_cpp(SEXP model) {
  return external_pointer<Model<>>(model)->size();
}

[[cpp11::register]]
SEXP set_agents_data_cpp(SEXP model, SEXP data, int ncols) {

  external_pointer<Model<>> modelptr(model);
  modelptr->set_agents_data(
    REAL(data),
    ncols
  );

  return model;

}

[[cpp11::register]]
int get_agents_data_ncols_cpp(SEXP model) {

  return
    static_cast<int>(
      external_pointer<Model<>>(model)->get_agents_data_ncols()
    );

}

[[cpp11::register]]
SEXP get_virus_model_cpp(SEXP model, int virus_pos) {
  external_pointer<Model<>> modelptr(model);

  external_pointer<Virus<>> res(
      &modelptr->get_virus(static_cast<size_t>(virus_pos)),
      false
  );

  return res;

}

[[cpp11::register]]
SEXP get_tool_model_cpp(SEXP model, int tool_pos) {
  external_pointer<Model<>> modelptr(model);

  external_pointer<Tool<>> res(
      &modelptr->get_tool(static_cast<size_t>(tool_pos)),
      false
  );

  return res;

}

[[cpp11::register]]
SEXP initial_states_cpp(SEXP model, cpp11::doubles proportions) {

  external_pointer<Model<>> modelptr(model);

  std::vector< double > states_vec(proportions.begin(), proportions.end());

  modelptr->initial_states(states_vec, std::vector< int >({}));

  return model;

}

// Function for cloning a model
[[cpp11::register]]
SEXP clone_model_cpp(const SEXP & model) {

  external_pointer<const Model<>> modelptr(model);

  external_pointer<Model<>> cloned(
    new Model<>(*modelptr)
  );

  // The copied global events call the same R functions, so the clone keeps
  // them alive too (see add_globalevent_cpp()).
  R_SetExternalPtrProtected(cloned, R_ExternalPtrProtected(model));

  return cloned;

}

[[cpp11::register]]
void draw_mermaid_cpp(
    SEXP model,
    std::string fn_output,
    bool self
) {

  external_pointer<Model<>> modelptr(model);
  modelptr->draw(
    DiagramType::Mermaid,
    fn_output,
    self
  );

}

[[cpp11::register]]
std::vector<double> get_contact_matrix_cpp(SEXP model) {

  // The SEXP stores a pointer allocated as a derived type (e.g.
  // ModelSEIRMixing) which inherits from both Model<> and ContactMatrix.
  // We must recover the correct Model<>* first, then dynamic_cast to
  // ContactMatrix* so that C++ applies the proper subobject offset.
  cpp11::external_pointer<epiworld::Model<>> base_ptr(model);
  auto* cm_ptr = dynamic_cast<epiworld::ContactMatrix*>(base_ptr.get());
  if (cm_ptr == nullptr)
  {
      throw std::logic_error(
          "The get_contact_matrix function can only be used with models that "
          "inherit from ContactMatrix. This is because the function relies on "
          "the contact matrix mechanism to retrieve the contact matrix."
      );
  }

  return cm_ptr->get_contact_matrix();
}

[[cpp11::register]]
SEXP set_contact_matrix_cpp(
  SEXP model,
  std::vector<double> contact_matrix,
  bool as_backup
) {

  // The SEXP stores a pointer allocated as a derived type (e.g.
  // ModelSEIRMixing) which inherits from both Model<> and ContactMatrix.
  // We must recover the correct Model<>* first, then dynamic_cast to
  // ContactMatrix* so that C++ applies the proper subobject offset.
  cpp11::external_pointer<epiworld::Model<>> base_ptr(model);
  auto* cm_ptr = dynamic_cast<epiworld::ContactMatrix*>(base_ptr.get());
  if (cm_ptr == nullptr)
  {
      throw std::logic_error(
          "The set_contact_matrix function can only be used with models that "
          "inherit from ContactMatrix. This is because the function relies on "
          "the contact matrix mechanism to set the contact matrix."
      );
  }

  cm_ptr->set_contact_matrix(contact_matrix, as_backup);

  return model;

}

// // Set contact matrix for ModelMeaslesMixing
// [[cpp11::register]]
// void set_contact_matrix_mixing_cpp(
//   SEXP model,
//   std::vector<double> contact_matrix
// ) {
//   cpp11::external_pointer<measles::ModelMeaslesMixing<>> ptr(model);
//   ptr->set_contact_matrix(contact_matrix);
// }
