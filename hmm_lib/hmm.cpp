#include "hmm.h"
#include <cmath>
#include <limits>
#include <algorithm>

HMMModel::HMMModel() {
    start = {0.5, 0.5};
    trans = {{{0.5, 0.5}, {0.4, 0.6}}}; // trans[H]={H->H, H->L}; trans[L]={L->H, L->L}
    emission = {{{0.2,0.3,0.3,0.2}, {0.3,0.2,0.2,0.3}}};
}

HMM::HMM() : model_() {}

void HMM::set_model(const HMMModel& m) {
    model_ = m;
}

int HMM::sym_index(char c) const {
    switch (c) {
        case 'A': case 'a': return 0;
        case 'C': case 'c': return 1;
        case 'G': case 'g': return 2;
        case 'T': case 't': return 3;
        default:
            throw std::invalid_argument(std::string("Invalid base: ") + c);
    }
}

std::string HMM::viterbi(const std::string& seq) const {
    if (seq.empty()) return "";

    const int N = 2; // states H,L
    const int T = (int)seq.size();

    // convert to log-probs
    auto log = [](double x)->double { return std::log(x); };

    std::vector<std::array<double,2>> dp(T);
    std::vector<std::array<int,2>> ptr(T);

    // t=0
    int idx = sym_index(seq[0]);
    for (int s=0;s<N;++s) {
        double emit = model_.emission[s][idx];
        dp[0][s] = std::log(model_.start[s]) + std::log(emit);
        ptr[0][s] = -1;
    }

    // recursion
    for (int t=1;t<T;++t) {
        idx = sym_index(seq[t]);
        for (int s=0;s<N;++s) {
            double bestVal = -std::numeric_limits<double>::infinity();
            int bestState = -1;
            for (int sp=0;sp<N;++sp) {
                double val = dp[t-1][sp] + std::log(model_.trans[sp][s]);
                if (val > bestVal) {
                    bestVal = val;
                    bestState = sp;
                }
            }
            dp[t][s] = bestVal + std::log(model_.emission[s][idx]);
            ptr[t][s] = bestState;
        }
    }

    // termination
    double bestVal = dp[T-1][0];
    int bestState = 0;
    if (dp[T-1][1] > bestVal) { bestVal = dp[T-1][1]; bestState = 1; }

    // backtrace
    std::string path(T, 'H');
    int cur = bestState;
    for (int t=T-1;t>=0;--t) {
        path[t] = (cur==0 ? 'H' : 'L');
        cur = ptr[t][cur];
        if (t==0) break;
    }
    return path;
}

double HMM::forward_probability(const std::string& seq) const {
    if (seq.empty()) return 0.0;
    const int N = 2;
    const int T = (int)seq.size();

    std::vector<std::array<double,2>> alpha(T);
    std::vector<double> c(T); // scaling factors

    // t=0
    int idx = sym_index(seq[0]);
    double sum0 = 0.0;
    for (int s=0;s<N;++s) {
        alpha[0][s] = model_.start[s] * model_.emission[s][idx];
        sum0 += alpha[0][s];
    }
    if (sum0 == 0.0) return 0.0;
    c[0] = 1.0 / sum0;
    for (int s=0;s<N;++s) alpha[0][s] *= c[0];

    // recursion
    for (int t=1;t<T;++t) {
        idx = sym_index(seq[t]);
        double sumt = 0.0;
        for (int s=0;s<N;++s) {
            double tmp = 0.0;
            for (int sp=0;sp<N;++sp) {
                tmp += alpha[t-1][sp] * model_.trans[sp][s];
            }
            alpha[t][s] = tmp * model_.emission[s][idx];
            sumt += alpha[t][s];
        }
        if (sumt == 0.0) return 0.0;
        c[t] = 1.0 / sumt;
        for (int s=0;s<N;++s) alpha[t][s] *= c[t];
    }

    // log probability = - sum log(c[t]), probability = exp(logp)
    double logp = 0.0;
    for (int t=0;t<T;++t) logp -= std::log(c[t]);
    double prob = std::exp(logp);
    return prob;
}
