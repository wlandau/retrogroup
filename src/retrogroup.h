#ifndef RETROGROUP_H
#define RETROGROUP_H

#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

SEXP retrogroup_cox_fit(SEXP z, SEXP t, SEXP d, SEXP members);
void R_init_retrogroup(DllInfo *dll);

#endif
