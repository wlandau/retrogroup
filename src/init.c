#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

#include "retrogroup.h"

static const R_CallMethodDef call_methods[] = {
  {"retrogroup_cox_fit", (DL_FUNC) &retrogroup_cox_fit, 4},
  {NULL, NULL, 0}
};

void R_init_retrogroup(DllInfo *dll) {
  R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
