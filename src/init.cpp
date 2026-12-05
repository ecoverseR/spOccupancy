#include <stdlib.h> // for NULL
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include "spOccupancy.h"

static const R_CallMethodDef CallEntries[] = {
    {"PGOcc", (DL_FUNC) &PGOcc, 35},
    {"spPGOcc", (DL_FUNC) &spPGOcc, 52}, 
    {"spPGOccNNGP", (DL_FUNC) &spPGOccNNGP, 59},
    {"spPGOccPredict", (DL_FUNC) &spPGOccPredict, 17},
    {"spPGOccNNGPPredict", (DL_FUNC) &spPGOccNNGPPredict, 22},
    {"msPGOcc", (DL_FUNC) &msPGOcc, 43},
    {"spMsPGOcc", (DL_FUNC) &spMsPGOcc, 59},
    {"spMsPGOccNNGP", (DL_FUNC) &spMsPGOccNNGP, 65},
    {"spMsPGOccPredict", (DL_FUNC) &spMsPGOccPredict, 18},
    {"spMsPGOccNNGPPredict", (DL_FUNC) &spMsPGOccNNGPPredict, 20},
    {"intPGOcc", (DL_FUNC) &intPGOcc, 45},
    {"spIntPGOcc", (DL_FUNC) &spIntPGOcc, 59},
    {"spIntPGOccNNGP", (DL_FUNC) &spIntPGOccNNGP, 65},
    {"lfMsPGOcc", (DL_FUNC) &lfMsPGOcc, 45},
    {"sfMsPGOccNNGP", (DL_FUNC) &sfMsPGOccNNGP, 65},
    {"sfMsPGOccNNGPPredict", (DL_FUNC) &sfMsPGOccNNGPPredict, 26},
    {"lfJSDM", (DL_FUNC) &lfJSDM, 26},
    {"sfJSDMNNGP", (DL_FUNC) &sfJSDMNNGP, 49},
    {"tPGOcc", (DL_FUNC) &tPGOcc, 44},
    {"stPGOccNNGP", (DL_FUNC) &stPGOccNNGP, 65},
    {"stPGOccNNGPPredict", (DL_FUNC) &stPGOccNNGPPredict, 24},
    {"svcPGBinomNNGP", (DL_FUNC) &svcPGBinomNNGP, 45},
    {"svcPGOccNNGPPredict", (DL_FUNC) &svcPGOccNNGPPredict, 25},
    {"svcPGOccNNGP", (DL_FUNC) &svcPGOccNNGP, 60},
    {"svcTPGBinomNNGP", (DL_FUNC) &svcTPGBinomNNGP, 51},
    {"svcTPGOccNNGPPredict", (DL_FUNC) &svcTPGOccNNGPPredict, 27},
    {"svcTPGOccNNGP", (DL_FUNC) &svcTPGOccNNGP, 65},
    {"intMsPGOcc", (DL_FUNC) &intMsPGOcc, 46},
    {"postHocLM", (DL_FUNC) &postHocLM, 21},
    {"svcMsPGOccNNGP", (DL_FUNC) &svcMsPGOccNNGP, 65},
    {"svcMsPGOccNNGPPredict", (DL_FUNC) &svcMsPGOccNNGPPredict, 24},
    {"tMsPGOcc", (DL_FUNC) &tMsPGOcc, 50},
    {"stMsPGOccNNGP", (DL_FUNC) &stMsPGOccNNGP, 60},
    {"svcTMsPGOccNNGP", (DL_FUNC) &svcTMsPGOccNNGP, 63},
    {"svcTMsPGOccNNGPPredict", (DL_FUNC) &svcTMsPGOccNNGPPredict, 29},
    {"tIntPGOcc", (DL_FUNC) &tIntPGOcc, 52},
    {"stIntPGOccNNGP", (DL_FUNC) &stIntPGOccNNGP, 60},
    {"svcTIntPGOccNNGP", (DL_FUNC) &svcTIntPGOccNNGP, 60},
    {"fpPGOcc", (DL_FUNC) &fpPGOcc, 51},
    {"spFpPGOccNNGP", (DL_FUNC) &spFpPGOccNNGP, 63},
    {"svcFpPGOccNNGP", (DL_FUNC) &svcFpPGOccNNGP, 64},
    {"idist", (DL_FUNC) &idist, 6},
    {"mkSpCov", (DL_FUNC) &mkSpCov, 7},
    {"mkUIndx", (DL_FUNC) &mkUIndx, 8},
    {"mkNNIndx", (DL_FUNC) &mkNNIndx, 7},
    {"mkNNIndxCB", (DL_FUNC) &mkNNIndxCB, 7},
    {NULL, NULL, 0}
};

// extern "C" so the symbol is not C++-mangled: R looks up R_init_<pkg> by its
// plain C name, and without it the registration below never runs.
extern "C" void R_init_spOccupancy(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}

