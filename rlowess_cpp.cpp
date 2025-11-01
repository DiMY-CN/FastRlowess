#include "mex.h"
#include "matrix.h"
#include <vector>
#include <string>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <climits>
#include <cctype>

using std::vector;
using std::string;

static inline bool isFinite(double v){ return std::isfinite(v); }
static inline double myAbs(double v){ return std::fabs(v); }

struct Options {
    int iter  = 5;
    int delta = 1;
};

enum NanMode { OMIT=0, INCLUDE=1 };

// ---------- Helpers: MATLAB <-> C++ parsing ----------

static std::string getString(const mxArray* a){
    if(!a) return std::string();
    if(!mxIsChar(a)){
        mexErrMsgIdAndTxt("robust_lowess_mex:Type","Expected a character array (string).");
    }
    char* c = mxArrayToString(a);
    std::string s = c ? std::string(c) : std::string();
    if(c) mxFree(c);
    return s;
}

static double getScalarOr(const mxArray* st, const char* name, double def){
    if(!mxIsStruct(st)) return def;
    mxArray* f = mxGetField(st,0,name);
    if(!f) return def;
    if(!mxIsDouble(f) || mxIsComplex(f) || mxGetNumberOfElements(f)!=1)
        mexErrMsgIdAndTxt("robust_lowess_mex:Type","Field %s must be scalar double.", name);
    return *mxGetPr(f);
}

// ---------- Median / MAD (ignore NaN) per column ----------

static double medianIgnoreNaN(vector<double>& buf){
    size_t n = buf.size();
    if(n==0) return std::numeric_limits<double>::quiet_NaN();
    size_t mid = n/2;
    std::nth_element(buf.begin(), buf.begin()+mid, buf.end());
    double med = buf[mid];
    if((n & 1)==0){
        double a = med;
        std::nth_element(buf.begin(), buf.begin()+mid-1, buf.end());
        double b = buf[mid-1];
        med = 0.5*(a+b);
    }
    return med;
}

// Reuse scratch to avoid repeated allocations
static void columnMedianMAD(const double* colY, const double* colYhat, mwSize N,
                            double& med, double& mad, vector<double>& scratch){
    scratch.clear();
    scratch.reserve(N);
    for(mwSize i=0;i<N;++i){
        double xi = colY[i];
        double yi = colYhat[i];
        if(isFinite(xi) && isFinite(yi)) scratch.push_back(xi - yi);
    }
    med = medianIgnoreNaN(scratch);
    if(scratch.empty()){ mad = std::numeric_limits<double>::quiet_NaN(); return; }
    for(double& v: scratch) v = myAbs(v - med);
    mad = medianIgnoreNaN(scratch);
}

// ---------- Permute dim to front and flatten to N x M ----------

struct Shape {
    vector<mwSize> dims;
    mwSize nd=0, N=0, M=0, dim=0;
    vector<mwIndex> otherDims;
    vector<mwSize> strides;
};

static Shape analyzeShape(const mxArray* X, mwIndex dim /*1-based or 0 for auto*/){
    Shape s;
    s.nd = mxGetNumberOfDimensions(X);
    const mwSize* d = mxGetDimensions(X);
    s.dims.assign(d, d+s.nd);

    if(dim==0){
        mwIndex found = 0;
        for(mwIndex k=0;k<s.nd;++k){ if(s.dims[k]>1){ found = k+1; break; } }
        if(found==0) found = 1;
        dim = found;
    }
    if(dim<1 || dim> s.nd)
        mexErrMsgIdAndTxt("robust_lowess_mex:Dim","Invalid dim.");
    s.dim = dim-1;

    s.N = s.dims[s.dim];
    mwSize total = 1;
    for(mwIndex k=0;k<s.nd;++k) total *= s.dims[k];
    s.M = total / s.N;

    for(mwIndex k=0;k<s.nd;++k) if(k!=s.dim) s.otherDims.push_back(k);

    s.strides.resize(s.nd,1);
    for(mwIndex k=1;k<s.nd;++k) s.strides[k] = s.strides[k-1]*s.dims[k-1];
    return s;
}

static void copyToNM(const mxArray* X, const Shape& sh, vector<double>& outNM){
    const double* p = mxGetPr(X);
    outNM.assign(sh.N*sh.M, 0.0);
    vector<mwIndex> subs(sh.nd,0);
    vector<mwIndex> odims = sh.otherDims;
    vector<mwSize>   odSizes; odSizes.reserve(odims.size());
    for(auto k:odims) odSizes.push_back(sh.dims[k]);

    for(mwIndex c=0;c<sh.M;++c){
        mwIndex tmp=c;
        for(mwIndex t=0;t<odims.size();++t){
            mwSize base = odSizes[t];
            subs[odims[t]] = tmp % base;
            tmp /= base;
        }
        for(mwIndex r=0;r<sh.N;++r){
            subs[sh.dim] = r;
            mwSize idx = 0;
            for(mwIndex k=0;k<sh.nd;++k) idx += subs[k]*sh.strides[k];
            outNM[r + sh.N*c] = p[idx];
        }
    }
}

static void copyFromNM(mxArray* Y, const Shape& sh, const vector<double>& inNM){
    double* p = mxGetPr(Y);
    vector<mwIndex> subs(sh.nd,0);
    vector<mwIndex> odims = sh.otherDims;
    vector<mwSize>   odSizes; odSizes.reserve(odims.size());
    for(auto k:odims) odSizes.push_back(sh.dims[k]);

    for(mwIndex c=0;c<sh.M;++c){
        mwIndex tmp=c;
        for(mwIndex t=0;t<odims.size();++t){
            mwSize base = odSizes[t];
            subs[odims[t]] = tmp % base;
            tmp /= base;
        }
        for(mwIndex r=0;r<sh.N;++r){
            subs[sh.dim] = r;
            mwSize idx = 0;
            for(mwIndex k=0;k<sh.nd;++k) idx += subs[k]*sh.strides[k];
            p[idx] = inNM[r + sh.N*c];
        }
    }
}

// ---------- Precompute windows & tricube kernels ----------

struct Precomp {
    vector<int>    idxMat; // window x ne
    vector<double> Wd;     // window x ne
    int window=0, ne=0;
};

static Precomp precomputeWindowsKernels(mwSize N, int window, const vector<int>& idx_eval){
    Precomp P; P.window=window; P.ne=(int)idx_eval.size();
    P.idxMat.assign(window*P.ne, 0);
    P.Wd.assign(window*P.ne, 0.0);

    for(int t=0;t<P.ne;++t){
        int j = idx_eval[t]; // 1..N
        int L=j, R=j, cnt=1;
        while(cnt<window){
            int dL = (L>1)      ? std::abs((L-1)-j) : INT_MAX;
            int dR = (R<(int)N) ? std::abs((R+1)-j) : INT_MAX;
            if(dL<=dR){ if(L>1) L--; else R++; }
            else      { if(R<(int)N) R++; else L--; }
            cnt++;
            if(L==1 && R==(int)N) break;
        }
        for(int k=0;k<window;++k){
            int idx = L + k;
            P.idxMat[k + window*t] = (idx<=R ? idx : R);
        }
        int dd = std::max(std::abs(L-j), std::abs(R-j));
        if(dd<=0) dd=1;
        for(int k=0;k<window;++k){
            int ii = P.idxMat[k + window*t];
            double u  = std::min(1.0, std::abs(ii - j) / (double)dd);
            double u2 = u * u;
            double u3 = u2 * u;
            double t1 = 1.0 - u3;
            P.Wd[k + window*t] = t1 * t1 * t1; // (1 - u^3)^3
        }
    }
    return P;
}

// ---------- Local linear fit (vectorized across channels) ----------
// When writeFull=true, write directly into the N×M output (delta==1); otherwise write into the ne×M evaluation output.
// When rw==nullptr and (!omit || no NaNs), precompute Sw/Sz/Szz for each evaluation (these sums are independent of channels).

static void localLinearFitEvalMulti(
    const vector<double>& X, mwSize N, mwSize M,
    const vector<int>& idx_eval, const Precomp& P,
    const vector<double>* rw, bool is_omit, bool is_incl,
    bool writeFull, vector<double>& outEvalOrFull,
    bool canPrecomputeBaseSums
){
    const int window = P.window;
    const int ne     = P.ne;
    const double eps = std::numeric_limits<double>::epsilon();

    // Preallocate output
    if(writeFull){
        // Size should be N*M
        if(outEvalOrFull.size() != (size_t)N*M) outEvalOrFull.assign((size_t)N*M, mxGetNaN());
        else std::fill(outEvalOrFull.begin(), outEvalOrFull.end(), mxGetNaN());
    }else{
        if(outEvalOrFull.size() != (size_t)ne*M) outEvalOrFull.assign((size_t)ne*M, mxGetNaN());
        else std::fill(outEvalOrFull.begin(), outEvalOrFull.end(), mxGetNaN());
    }

    // Precompute Sw/Sz/Szz that are independent of channels (only when rw==nullptr and no NaNs are needed)
    vector<double> Sw0, Sz0, Szz0;
    if(!rw && canPrecomputeBaseSums){
        Sw0.assign(ne, 0.0);  Sz0.assign(ne, 0.0);  Szz0.assign(ne, 0.0);
        for(int t=0;t<ne;++t){
            const int j = idx_eval[t];
            const int*    idxCol = &P.idxMat[(size_t)window*t];
            const double* wd     = &P.Wd   [(size_t)window*t];
            double Sw=0.0, Sz=0.0, Szz=0.0;
            for(int k=0;k<window;++k){
                const double w = wd[k];
                if(w<=0.0) continue;
                const double zk = (double)idxCol[k] - (double)j;
                Sw  += w;
                Sz  += w * zk;
                Szz += w * zk * zk;
            }
            Sw0[t]=Sw; Sz0[t]=Sz; Szz0[t]=Szz;
        }
    }

    for(int t=0;t<ne;++t){
        const int j = idx_eval[t];
        const int*    idxCol = &P.idxMat[(size_t)window*t];
        const double* wd     = &P.Wd   [(size_t)window*t];

        for(mwSize c=0;c<M;++c){
            const double* xcol = &X[(size_t)N*c];

            // include: any NaN -> this channel at this position is directly NaN
            if(is_incl){
                bool anyNaN=false;
                for(int k=0;k<window;++k){
                    const double v = xcol[(size_t)(idxCol[k]-1)];
                    if(!isFinite(v)){ anyNaN=true; break; }
                }
                if(anyNaN){
                    const size_t outIdx = writeFull
                        ? ((size_t)(j-1) + (size_t)N*c)
                        : ((size_t)t     + (size_t)ne*c);
                    outEvalOrFull[outIdx] = mxGetNaN();
                    continue;
                }
            }

            double S_w, S_z, S_zz;
            double S_y = 0.0, S_zy = 0.0;

            if(!rw && canPrecomputeBaseSums){
                S_w  = Sw0[t]; S_z = Sz0[t]; S_zz = Szz0[t];
                // Only compute quantities related to y (do not touch omit, as it is assumed that no NaNs need to be dropped by channel here)
                for(int k=0;k<window;++k){
                    const mwSize row = (mwSize)(idxCol[k]-1);
                    const double y = xcol[row];
                    const double w = wd[k];
                    if(w<=0.0) continue;
                    const double zk = (double)idxCol[k] - (double)j;
                    S_y  += w * y;
                    S_zy += w * zk * y;
                }
            }else{
                // General case: compute all weighted moments by channel (supports omit and/or rw)
                S_w = 0.0; S_z = 0.0; S_zz = 0.0;
                for(int k=0;k<window;++k){
                    const mwSize row = (mwSize)(idxCol[k]-1);
                    double y = xcol[row];
                    double w = wd[k];
                    if(rw) w *= (*rw)[row + N*c];
                    if(is_omit && !isFinite(y)) continue;
                    if(w<=0.0) continue;
                    const double zk = (double)idxCol[k] - (double)j;
                    S_w  += w;
                    S_z  += w * zk;
                    S_zz += w * zk * zk;
                    S_y  += w * y;
                    S_zy += w * zk * y;
                }
            }

            if(S_w <= eps){
                const size_t outIdx = writeFull
                    ? ((size_t)(j-1) + (size_t)N*c)
                    : ((size_t)t     + (size_t)ne*c);
                outEvalOrFull[outIdx] = mxGetNaN();
                continue;
            }

            const double den = S_w * S_zz - S_z * S_z;
            double ypred;
            if(std::abs(den) <= eps){
                // Use weighted mean when degenerate
                ypred = S_y / S_w;
            }else{
                const double b = (S_w * S_zy - S_z * S_y) / den;
                const double a = (S_y - S_z * b) / S_w; // Predict at evaluation point z=0
                ypred = a;
            }

            const size_t outIdx = writeFull
                ? ((size_t)(j-1) + (size_t)N*c)
                : ((size_t)t     + (size_t)ne*c);
            outEvalOrFull[outIdx] = ypred;
        }
    }
}

// ---------- Linear interpolation (with linear extrap) ----------
// Reuse external buffer y_full (can be resized to N in advance)
static void interp1_linear_full(
    const vector<int>& idx_eval, const vector<double>& y_eval, // size ne
    mwSize N, vector<double>& y_full
){
    const int ne = (int)idx_eval.size();
    if((mwSize)y_full.size() != N) y_full.resize(N);
    std::fill(y_full.begin(), y_full.end(), mxGetNaN());
    if(ne<=0) return;
    if(ne==1){
        std::fill(y_full.begin(), y_full.end(), y_eval[0]);
        return;
    }
    // segments
    for(int seg=0; seg<ne-1; ++seg){
        int i0 = idx_eval[seg]-1, i1 = idx_eval[seg+1]-1;
        double y0 = y_eval[seg], y1 = y_eval[seg+1];
        int len = i1 - i0;
        if(len<=0) continue;
        double slope = (isFinite(y0) && isFinite(y1)) ? (y1 - y0)/len : std::numeric_limits<double>::quiet_NaN();
        for(int k=0;k<=len;++k){
            if(isFinite(slope)) y_full[i0 + k] = y0 + slope*k;
            else                y_full[i0 + k] = mxGetNaN();
        }
    }
    // left extrap
    {
        int i0 = idx_eval[0]-1;
        double y0 = y_eval[0], y1 = y_eval[1];
        int j0 = idx_eval[0]-1, j1 = idx_eval[1]-1;
        double slope = (isFinite(y0) && isFinite(y1)) ? (y1 - y0) / (double)(j1 - j0) : 0.0;
        for(int i=0;i<i0;++i) y_full[i] = isFinite(y0) ? (y0 + slope*(i - j0)) : mxGetNaN();
    }
    // right extrap
    {
        int ilast = idx_eval[ne-1]-1;
        double y0 = y_eval[ne-2], y1 = y_eval[ne-1];
        int j0 = idx_eval[ne-2]-1, j1 = idx_eval[ne-1]-1;
        double slope = (isFinite(y0) && isFinite(y1)) ? (y1 - y0) / (double)(j1 - j0) : 0.0;
        for(mwSize i=ilast;i<N;++i) y_full[i] = isFinite(y1) ? (y1 + slope*( (int)i - j1)) : mxGetNaN();
    }
}

// ---------- Final NaN window rule ----------

static void finalNanMaskApply(
    const vector<double>& X, mwSize N, mwSize M,
    int window, NanMode mode,
    vector<double>& Y
){
    int half = (window-1)/2;
    vector<int> prefixNonNaN((N+1)*M,0);
    vector<int> prefixNaN   ((N+1)*M,0);
    for(mwSize c=0;c<M;++c){
        int* pnz = &prefixNonNaN[(N+1)*c];
        int* pz  = &prefixNaN   [(N+1)*c];
        pnz[0]=0; pz[0]=0;
        for(mwSize i=0;i<N;++i){
            bool isn = !isFinite(X[i + N*c]);
            pnz[i+1] = pnz[i] + (isn ? 0 : 1);
            pz [i+1] = pz [i] + (isn ? 1 : 0);
        }
    }
    for(mwSize c=0;c<M;++c){
        int* pnz = &prefixNonNaN[(N+1)*c];
        int* pz  = &prefixNaN   [(N+1)*c];
        for(mwSize i=0;i<N;++i){
            int L = (int)i - half; if(L<0) L=0;
            int R = (int)i + half; if(R>(int)N-1) R=(int)N-1;
            int cntNonNaN = pnz[R+1] - pnz[L];
            int cntNaN    = pz [R+1] - pz [L];
            if(mode==INCLUDE){
                if(cntNaN>0) Y[i + N*c] = mxGetNaN();
            }else{
                if(cntNonNaN==0) Y[i + N*c] = mxGetNaN();
            }
        }
    }
}

// ============================================================
//                         MEX ENTRY
// ============================================================

void mexFunction(int nlhs, mxArray* plhs[], int nrhs, const mxArray* prhs[])
{
    // Signature: yhat = robust_lowess_mex(x, dim, window, nanflag, optionsStruct)
    if(nrhs < 4)
        mexErrMsgIdAndTxt("robust_lowess_mex:Args",
            "Usage: yhat = robust_lowess_mex(x, dim, window, nanflag, optionsStruct)");

    const mxArray* X = prhs[0];
    if(!mxIsDouble(X) || mxIsComplex(X))
        mexErrMsgIdAndTxt("robust_lowess_mex:Type","x must be real double.");

    // dim (1-based; 0=auto)
    double dim_d = mxGetScalar(prhs[1]);
    if(!std::isfinite(dim_d))
        mexErrMsgIdAndTxt("robust_lowess_mex:Dim","dim must be a finite scalar.");
    mwIndex dimArg = (mwIndex)std::llround(dim_d);
    if(dimArg < 0)
        mexErrMsgIdAndTxt("robust_lowess_mex:Dim","dim must be >= 0 (0 = auto).");

    // window
    double window_d = mxGetScalar(prhs[2]);
    if(!(window_d > 0)) mexErrMsgIdAndTxt("robust_lowess_mex:Arg","window must be > 0");
    int window = (int)std::llround(window_d);
    if(window < 3) window = 3;
    if((window & 1)==0) window += 1; // odd

    // nanflag
    string nanflag = getString(prhs[3]);
    for(auto &ch: nanflag) ch = (char)std::tolower((unsigned char)ch);
    NanMode nanMode;
    if(nanflag=="omitmissing"||nanflag=="omitnan") nanMode = OMIT;
    else if(nanflag=="includemissing"||nanflag=="includenan") nanMode = INCLUDE;
    else mexErrMsgIdAndTxt("robust_lowess_mex:NanFlag","nanflag must be omitmissing/omitnan or includemissing/includenan.");

    // options (iter, delta)
    Options opt;
    if(nrhs >= 5 && mxIsStruct(prhs[4])){
        const mxArray* st = prhs[4];
        opt.iter  = (int)std::llround(getScalarOr(st,"iter", 5));
        opt.delta = (int)std::llround(getScalarOr(st,"delta",1));
    }
    if(opt.iter  < 0) opt.iter  = 0;
    if(opt.delta < 1) opt.delta = 1;

    // Analyze shape and copy to N x M
    Shape sh = analyzeShape(X, dimArg);
    if(window > (int)sh.N) window = (int)(2*((sh.N-1)/2)+1);
    vector<double> Xnm; copyToNM(X, sh, Xnm);

    const mwSize N = sh.N, M = sh.M;

    // Quick global NaN check (for precomputation optimization)
    bool hasAnyNaN = false;
    for(size_t i=0;i<Xnm.size();++i){ if(!isFinite(Xnm[i])){ hasAnyNaN=true; break; } }

    // idx_eval (1..N step delta)
    vector<int> idx_eval;
    idx_eval.reserve( (N + opt.delta - 1) / opt.delta );
    for(mwSize i=1;i<=N;i+=opt.delta) idx_eval.push_back((int)i);
    const int ne = (int)idx_eval.size();

    // Precompute windows and tricube
    Precomp P = precomputeWindowsKernels(N, window, idx_eval);

    // Output buffers
    vector<double> yhat(N*M, mxGetNaN());
    vector<double> yhat_eval;          // used when delta>1
    vector<double> colEval, colFull;   // interp scratch (reused)
    colEval.resize(ne);
    colFull.resize(N);

    // Initial fitting (rw=nullptr)
    const bool canPrecompute = (!hasAnyNaN || nanMode==INCLUDE) ? true : (nanMode==OMIT ? false : true);
    const bool writeFull0 = (opt.delta==1);
    localLinearFitEvalMulti(Xnm, N, M, idx_eval, P, nullptr,
                            /*is_omit*/ (nanMode==OMIT),
                            /*is_incl*/ (nanMode==INCLUDE),
                            /*writeFull*/ writeFull0,
                            /*out*/ writeFull0 ? yhat : yhat_eval,
                            /*canPrecomputeBaseSums*/ (! (nanMode==OMIT && hasAnyNaN)) );

    if(opt.delta>1){
        // expand eval -> full for each channel
        for(mwSize c=0;c<M;++c){
            for(int t=0;t<ne;++t) colEval[t] = yhat_eval[(size_t)t + (size_t)ne*c];
            interp1_linear_full(idx_eval, colEval, N, colFull);
            for(mwSize i=0;i<N;++i) yhat[i + N*c] = colFull[i];
        }
    }

    // Robust iteration
    vector<double> rw(N*M, 0.0);
    vector<double> scratchMAD; scratchMAD.reserve(N);
    for(int it=0; it<opt.iter; ++it){
        // MAD-based Tukey weights per column
        for(mwSize c=0;c<M;++c){
            double med=mxGetNaN(), mad=mxGetNaN();
            columnMedianMAD(&Xnm[N*c], &yhat[N*c], N, med, mad, scratchMAD);
            if(!isFinite(mad) || mad<=std::numeric_limits<double>::epsilon()){
                for(mwSize i=0;i<N;++i){
                    double xi = Xnm[i + N*c];
                    double yi = yhat[i + N*c];
                    rw[i + N*c] = (isFinite(xi) && isFinite(yi)) ? 1.0 : 0.0;
                }
            }else{
                double denom = 6.0 * mad;
                for(mwSize i=0;i<N;++i){
                    double xi = Xnm[i + N*c];
                    double yi = yhat[i + N*c];
                    if(!isFinite(xi) || !isFinite(yi)){ rw[i+N*c]=0.0; continue; }
                    double u = (xi - yi) / denom;
                    double au = std::fabs(u);
                    if(au >= 1.0) rw[i + N*c] = 0.0;
                    else{
                        double t = 1.0 - u*u;
                        rw[i + N*c] = t*t;
                    }
                }
            }
        }

        // Refit with rw
        const bool writeFullIter = (opt.delta==1);
        localLinearFitEvalMulti(Xnm, N, M, idx_eval, P, &rw,
                                (nanMode==OMIT), (nanMode==INCLUDE),
                                writeFullIter,
                                writeFullIter ? yhat : yhat_eval,
                                /*canPrecomputeBaseSums*/ false);

        if(opt.delta>1){
            for(mwSize c=0;c<M;++c){
                for(int t=0;t<ne;++t) colEval[t] = yhat_eval[(size_t)t + (size_t)ne*c];
                interp1_linear_full(idx_eval, colEval, N, colFull);
                for(mwSize i=0;i<N;++i) yhat[i + N*c] = colFull[i];
            }
        }
    }

    // Final NaN-window rule
    finalNanMaskApply(Xnm, N, M, window, nanMode, yhat);

    // Output with original shape
    mxArray* Y = mxCreateNumericArray(sh.nd, sh.dims.data(), mxDOUBLE_CLASS, mxREAL);
    copyFromNM(Y, sh, yhat);
    plhs[0] = Y;
}
