/*
 * This program is licensed granted by STATE UNIVERSITY OF CAMPINAS - UNICAMP ("University")
 * for use of MassCCS software ("the Software") through this website
 * https://github.com/cces-cepid/MassCCS (the "Website").
 *
 * By downloading the Software through the Website, you (the "License") are confirming that you agree
 * that your use of the Software is subject to the academic license terms.
 *
 * For more information about MassCCS please contact: 
 * skaf@unicamp.br (Munir S. Skaf)
 * guido@unicamp.br (Guido Araujo)
 * samuelcm@unicamp.br (Samuel Cajahuaringa)
 * danielzc@unicamp.br (Daniel L. Z. Caetano)
 * zanottol@unicamp.br (Leandro N. Zanotto)
 */ 

#include "headers/Input.h"
#include "headers/Constants.h"
#include "headers/Parallel.h"
#include <rapidjson/document.h>
#include <fstream>
#include <iostream>
#include <stdexcept>

using namespace std;

namespace {

// typed access to the options, with a clear message when the value is not valid
unsigned int getUint(const rapidjson::Document &d, const char *option, unsigned int value, unsigned int minimum) {
  if (d.HasMember(option)) {
    if (!d[option].IsUint()) throw runtime_error(string("input: ") + option + " must be a non-negative integer");
    value = d[option].GetUint();
  }
  if (value < minimum) throw runtime_error(string("input: ") + option + " must be at least " + to_string(minimum));
  return value;
}

double getPositive(const rapidjson::Document &d, const char *option, double value, bool zero = false) {
  if (d.HasMember(option)) {
    if (!d[option].IsNumber()) throw runtime_error(string("input: ") + option + " must be a number");
    value = d[option].GetDouble();
  }
  if (value < 0.0 || (value == 0.0 && !zero)) throw runtime_error(string("input: ") + option + " must be positive");
  return value;
}

string getString(const rapidjson::Document &d, const char *option, const string &value) {
  if (!d.HasMember(option)) return value;
  if (!d[option].IsString()) throw runtime_error(string("input: ") + option + " must be a string");
  return d[option].GetString();
}

unsigned int getYesNo(const rapidjson::Document &d, const char *option, string &value) {
  value = getString(d, option, value);
  if (value != "yes" && value != "no") throw runtime_error(string("input: ") + option + " must be yes or no");
  return value == "yes" ? 1 : 0;
}

} // namespace

/**
 * Constructor
 * @param input name of the json file
 */
Input::Input(char const *input) {
  ifstream inFile(input);
  if (!inFile) throw runtime_error(string("cannot open the input file ") + input);
  const string text((istreambuf_iterator<char>(inFile)), istreambuf_iterator<char>());

  rapidjson::Document d;
  d.Parse(text.c_str());
  if (d.HasParseError() || !d.IsObject()) throw runtime_error(string(input) + " is not a valid json file");

  // required parameter
  targetFilename = getString(d, "targetFileName", "");
  if (targetFilename.empty()) throw runtime_error("input: targetFileName not found");

  nProbe = getUint(d, "numberProbe", NPROBE, 1);             // trajectories for each CCS calculation
  nIter = getUint(d, "nIter", NITER, 1);                     // number of CCS calculations
  seed = getUint(d, "seed", SEED, 0);                        // seed of the random numbers
  nthreads = getUint(d, "nthreads", omp_get_max_threads(), 1);
  dt = getPositive(d, "dt", TIMESTEP);                       // time step in fs
  temperatureTarget = getPositive(d, "Temp", TEMPERATURE);   // temperature in Kelvin
  skin = getPositive(d, "skin", SKIN, true);                 // skin of cell size

  // gas buffer type
  gas_buffer_str = getString(d, "GasBuffer", "He");
  if (gas_buffer_str == "He") gas_buffer_flag = 1;
  else if (gas_buffer_str == "N2") gas_buffer_flag = 2;
  else if (gas_buffer_str == "CO2") gas_buffer_flag = 3;
  else if (gas_buffer_str == "Ar") gas_buffer_flag = 4;
  else if (gas_buffer_str == "co2") gas_buffer_flag = 5;
  else throw runtime_error("input: GasBuffer must be He, Ar, N2, CO2 or co2 (one site)");

  equipotential_str = "no";
  equipotential_flag = getYesNo(d, "Equipotential", equipotential_str);
  short_range_str = "yes";
  short_range_cutoff = getYesNo(d, "Short-range cutoff", short_range_str);
  lj_cutoff = getPositive(d, "LJ-cutoff", SHORT_CUTOFF);
  long_range = "no";
  long_range_flag = getYesNo(d, "Long-range forces", long_range);
  long_range_str = "yes";
  long_range_cutoff = getYesNo(d, "Long-range cutoff", long_range_str);
  coul_cutoff = getPositive(d, "Coul-cutoff", LONG_CUTOFF);
  polarizability_str = gas_buffer_flag == 1 ? "yes" : "no";
  polarizability_flag = getYesNo(d, "polarizability", polarizability_str);

  // polarizability of the gas
  const double alphas[] = {ALPHA_HE, ALPHA_N2, ALPHA_CO2, ALPHA_AR, ALPHA_co2};
  alpha = polarizability_flag ? getPositive(d, "alpha", alphas[gas_buffer_flag - 1], true) : 0.0;

  // force field file
  user_ff = getString(d, "force-field", "");
  user_ff_flag = user_ff.empty() ? 0 : 1;
}

/**
 * Print the options as requested; the interactions really applied are printed by System
 */
void Input::printReadInput() {
  cout << "*********************************************************"
            << endl;
  cout << "INPUT:: Simulation Parameters " << endl;
  cout << "*********************************************************"
            << endl;
  cout << "target filename                  : " << targetFilename << endl;
  cout << "number of probe                  : " << nProbe << endl;
  cout << "number of iterations             : " << nIter << endl;
  cout << "number of threads                : " << nthreads << endl;
  cout << "seed number                      : " << seed << endl;
  cout << "gas buffer                       : " << gas_buffer_str << endl;
  cout << "Target Temperature (K)           : " << temperatureTarget << endl;
  cout << "timestep (fs)                    : " << dt << endl;
  cout << "Skin cell size (Ang)             : " << skin << endl;
  cout << "Equipotential                    : " << equipotential_str << endl;
  cout << "Cut short-range interaction      : " << short_range_str << endl;
  if (short_range_cutoff == 1) {
  cout << "LJ cutoff (Ang)                  : " << lj_cutoff << endl;
  }
  cout << "Apply long-range interaction     : " << long_range << endl;
  cout << "Apply induced-dipole interaction : " << polarizability_str << endl;
  if (polarizability_flag == 1) {
  cout << "alpha (Ang^3)                    : " << alpha << endl;
  }
  cout << "Cut long-range interaction       : " << long_range_str << endl;
  if (long_range_cutoff == 1) {
  cout << "Coulomb cutoff (Ang)             : " << coul_cutoff << endl;
  }
  if (user_ff_flag == 1) {
    cout << "force-field                      : " << user_ff << endl;
  }
}
