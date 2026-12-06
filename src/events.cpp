
#include "cpp11.hpp"
#include "cpp11/external_pointer.hpp"
#include "cpp11/data_frame.hpp"
#include "epiworld-common.h"
#include "cpp11/sexp.hpp"

using namespace epiworld;
using namespace cpp11;

[[cpp11::register]]
SEXP globalevent_tool_logit_cpp(
    SEXP tool,
    std::vector< int > vars,
    std::vector< double > coefs,
    std::string name,
    int day
) {

    std::vector< size_t > vars_size_t(vars.begin(), vars.end());

    GlobalFun<int> event(epimodels::globalevent_tool_logit<int>(
        *cpp11::external_pointer<Tool<int>>(tool),
        vars_size_t,
        coefs
    ));

    cpp11::external_pointer<GlobalEvent<int>> ptr(
        new GlobalEvent<int>(event, name, day)
    );

    return ptr;

}

[[cpp11::register]]
SEXP globalevent_tool_cpp(
    SEXP tool,
    double prob,
    std::string name,
    int day
) {

    GlobalFun<int> event(epimodels::globalevent_tool<int>(
        *cpp11::external_pointer<Tool<int>>(tool),
        prob
    ));

    cpp11::external_pointer<GlobalEvent<int>> ptr(
        new GlobalEvent<int>(event, name, day)
    );

    return ptr;

}

[[cpp11::register]]
SEXP globalevent_set_param_cpp(
    std::string param,
    double value,
    std::string name,
    int day
) {

    GlobalFun<int> event(epimodels::globalevent_set_param<int>(
        param,
        value
    ));

    cpp11::external_pointer<GlobalEvent<int>> ptr(
        new GlobalEvent<int>(event, name, day)
    );

    return ptr;

}

[[cpp11::register]]
SEXP print_globalevent_cpp(
    SEXP event
) {

  external_pointer<GlobalEvent<int>> eventptr(event);

  eventptr->print();

  return event;

}


[[cpp11::register]]
SEXP add_globalevent_cpp(
    SEXP model,
    SEXP event
) {

  external_pointer<Model<int>> modelptr(model);
  external_pointer<GlobalEvent<int>> eventptr(event);

  modelptr->add_globalevent(*eventptr);

  // Events from globalevent_fun() keep their R function in the protected
  // slot of the event's external pointer. Append it to the model's protected
  // slot so the function lives as long as the model, while still being
  // traced by R's GC (a cycle through the model can then be collected).
  SEXP fun = R_ExternalPtrProtected(event);
  if (fun != R_NilValue) {
    SEXP funs = PROTECT(Rf_cons(fun, R_ExternalPtrProtected(model)));
    R_SetExternalPtrProtected(model, funs);
    UNPROTECT(1);
  }

  return model;

}

[[cpp11::register]]
SEXP rm_globalevent_cpp(
    SEXP model,
    std::string name
) {

  external_pointer<Model<int>> modelptr(model);

  modelptr->rm_globalevent(name);

  return model;

}

[[cpp11::register]]
SEXP globalevent_fun_cpp(
    SEXP fun,
    std::string name,
    int day
    ) {

  // NOTE: This lambda calls the R API. R is NOT thread-safe and must only be
  // called from the main thread. When used inside run_multiple() with
  // nthreads > 1, this lambda is invoked from OpenMP worker threads, which
  // is undefined behavior. Users must set nthreads = 1 when using
  // globalevent_fun() with run_multiple().
  //
  // The lambda holds a plain SEXP, not a cpp11::function: a preserved object
  // is a GC root, so a closure that can reach the model would keep the model
  // alive forever (#217). The function is kept alive by the protected slot of
  // the event's external pointer and, once added, of the model's.
  GlobalFun<int> fun_call = [fun](Model<int> * model) -> void {

    cpp11::external_pointer<Model<int>> modelptr(model, false);

    sexp modelptrs(modelptr);
    modelptrs.attr("class") = "epiworld_model";

    cpp11::function r_fun(fun);
    r_fun(modelptr);

    return;

  };

  external_pointer<GlobalEvent<int>> eventptr(
    new GlobalEvent<int>(fun_call, name, day)
  );

  R_SetExternalPtrProtected(eventptr, fun);

  return eventptr;


}
