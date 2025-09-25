#ifndef HMM_H
#define HMM_H

#include <string>
#include <vector>
#include <array>
#include <stdexcept>

struct HMMModel {
    // States: 0 = H, 1 = L
    std::array<double,2> start; // start probabilities
    std::array<std::array<double,2>,2> trans; // trans[i][j] i->j
    // emission[state][symbolIdx] A=0 C=1 G=2 T=3
    std::array<std::array<double,4>,2> emission;
    HMMModel();
};

class HMM {
public:
    HMM(); // usa modelo por defecto (imagen)
    void set_model(const HMMModel& m);

    // Viterbi: devuelve una cadena con 'H' o 'L' por cada base
    std::string viterbi(const std::string& seq) const;

    // Forward (con scaling): devuelve la probabilidad (double)
    double forward_probability(const std::string& seq) const;

private:
    HMMModel model_;
    int sym_index(char c) const;
};

#endif // HMM_H
