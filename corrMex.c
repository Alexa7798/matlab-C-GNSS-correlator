/* corrMex - early / prompt / late correlators of one 1 ms block (same maths as the MATLAB code in trackChunk.m)
   [R, Rb] = corrMex(buf, i0, blk, wStep, phase0, remCodePhase, codeStep, code, spc, conjIQ, isE, base, codeB)
   buf: 2 x M int8 [I;Q];  code: single (GPS [c(1023) c c(1)] ; Galileo 4092 chips);  build: mex -O corrMex.c   */
#include <math.h>
#include "mex.h"
static const double TWOPI = 6.283185307179586476925;
#define NL 16                                  /* samples handled together */
#define FX 4294967296.0                        /* code phase in 32.32 fixed point */

void mexFunction(int nlhs, mxArray *plhs[], int nrhs, const mxArray *prhs[])
{
    const signed char *buf;  const float *code, *codeB = 0;
    long i0, blk, n, M, nc, base;  int conjIQ, isE;
    double wStep, ph0, rem, step, spc;
    double Er = 0, Ei = 0, Pr = 0, Pi = 0, Lr = 0, Li = 0, Br = 0, Bi = 0;
    if (nrhs != 13) mexErrMsgTxt("corrMex: 13 inputs expected");
    if (mxGetClassID(prhs[0]) != mxINT8_CLASS || mxGetClassID(prhs[7]) != mxSINGLE_CLASS)
        mexErrMsgTxt("corrMex: buf must be int8 and code single");
    buf = (const signed char *)mxGetData(prhs[0]);  M = (long)mxGetN(prhs[0]);
    i0 = (long)mxGetScalar(prhs[1]);      blk = (long)mxGetScalar(prhs[2]);
    wStep = mxGetScalar(prhs[3]);         ph0 = mxGetScalar(prhs[4]);
    rem = mxGetScalar(prhs[5]);           step = mxGetScalar(prhs[6]);
    code = (const float *)mxGetData(prhs[7]);  nc = (long)mxGetNumberOfElements(prhs[7]);
    spc = mxGetScalar(prhs[8]);           conjIQ = mxGetScalar(prhs[9]) != 0;
    isE = mxGetScalar(prhs[10]) != 0;     base = (long)mxGetScalar(prhs[11]);
    if (isE && mxGetNumberOfElements(prhs[12]) == 4092) codeB = (const float *)mxGetData(prhs[12]);
    if (i0 < 0 || blk < 1 || i0 + blk > M) mexErrMsgTxt("corrMex: block outside the buffer");
    if (isE && nc != 4092) mexErrMsgTxt("corrMex: Galileo code must have 4092 chips");

    /* one rotator for carrier (and, Galileo, sub-carrier): exp(i*(a0 + n*dw)) */
    {
        double a0 = ph0 - (isE ? TWOPI*rem : 0), dw = wStep - (isE ? TWOPI*step : 0);
        double mr = cos(a0), mi = sin(a0), ar = cos(NL*dw), ai = sin(NL*dw), t;
        float orr[NL], oi[NL], yr[NL], yi[NL], ce[NL], cp[NL], cl[NL], cbv[NL];
        float aEr[NL] = {0}, aEi[NL] = {0}, aPr[NL] = {0}, aPi[NL] = {0}, aLr[NL] = {0}, aLi[NL] = {0}, aBr[NL] = {0}, aBi[NL] = {0};
        float ext[4096], extB[4096];
        const float *c0 = code, *cB = 0;
        long long ph = llround((rem + (isE ? (double)base : 0))*FX), dph = llround(step*FX), off = llround(spc*FX);
        const long long up = (1LL << 32) - 1;                 /* (v + up) >> 32 = ceil of the chip phase */
        long k, lim = isE ? 4096 : nc;
        double first = rem - spc, last = rem + (blk-1)*step + spc;
        if (isE) {                                            /* chips extended by the wrap-around        */
            for (k = 0; k < 4096; k++) ext[k] = code[(k + 4091) % 4092];
            if (codeB) for (k = 0; k < 4096; k++) extB[k] = codeB[(k + 4091) % 4092];
            c0 = ext;  if (codeB) cB = extB;
            if (base < 0 || base + last > 4094 || first < -1) mexErrMsgTxt("corrMex: code index out of range");
        } else if (ceil(first) < 0 || ceil(last) >= lim) mexErrMsgTxt("corrMex: code index out of range");
        for (k = 0; k < NL; k++) { orr[k] = (float)cos(k*dw);  oi[k] = (float)sin(k*dw);  cbv[k] = 0; }
        for (n = 0; n < blk; n += NL) {
            long m = blk - n < NL ? blk - n : NL;
            const signed char *x = buf + 2*(i0+n);
            float fr = (float)mr, fi = (float)mi, sg = conjIQ ? -1.0f : 1.0f;
            for (k = 0; k < NL; k++) { yr[k] = 0;  yi[k] = 0;  ce[k] = cp[k] = cl[k] = 0; }
            for (k = 0; k < m; k++) {
                long long v = ph + k*dph + up;
                long e = (long)((v - off) >> 32), p = (long)(v >> 32), l = (long)((v + off) >> 32);
                ce[k] = c0[e];  cp[k] = c0[p];  cl[k] = c0[l];
                if (cB) cbv[k] = cB[p];
                yr[k] = (float)x[2*k];  yi[k] = sg*(float)x[2*k+1];
            }
            for (k = 0; k < NL; k++) {                        /* vectorised by the compiler */
                float cr = fr*orr[k] - fi*oi[k], ci = fr*oi[k] + fi*orr[k];
                float vr = yr[k]*cr - yi[k]*ci,  vi = yr[k]*ci + yi[k]*cr;
                aEr[k] += ce[k]*vr;  aEi[k] += ce[k]*vi;  aPr[k] += cp[k]*vr;  aPi[k] += cp[k]*vi;
                aLr[k] += cl[k]*vr;  aLi[k] += cl[k]*vi;  aBr[k] += cbv[k]*vr; aBi[k] += cbv[k]*vi;
            }
            ph += NL*dph;
            t = mr*ar - mi*ai;  mi = mr*ai + mi*ar;  mr = t;
        }
        for (k = 0; k < NL; k++) {
            Er += aEr[k];  Ei += aEi[k];  Pr += aPr[k];  Pi += aPi[k];
            Lr += aLr[k];  Li += aLi[k];  Br += aBr[k];  Bi += aBi[k];
        }
    }
    if (isE) {                                        /* constant sub-carrier phase of the early / late replica */
        double c = cos(TWOPI*spc), s = sin(TWOPI*spc), t;
        t = Er*c - Ei*s;  Ei = Er*s + Ei*c;  Er = t;
        t = Lr*c + Li*s;  Li = Li*c - Lr*s;  Lr = t;
    }
    plhs[0] = mxCreateDoubleMatrix(3, 1, mxCOMPLEX);
    mxGetPr(plhs[0])[0] = Er;  mxGetPr(plhs[0])[1] = Pr;  mxGetPr(plhs[0])[2] = Lr;
    mxGetPi(plhs[0])[0] = Ei;  mxGetPi(plhs[0])[1] = Pi;  mxGetPi(plhs[0])[2] = Li;
    if (nlhs > 1) {
        plhs[1] = mxCreateDoubleMatrix(1, 1, mxCOMPLEX);
        mxGetPr(plhs[1])[0] = Br;  mxGetPi(plhs[1])[0] = Bi;
    }
}
