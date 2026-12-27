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

#include "headers/MoleculeTarget.h"
#include "headers/Constants.h"
#include <algorithm>
#include <cctype>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

using namespace std;

namespace {

ifstream openFile(const string &filename) {
  ifstream file(filename);
  if (!file) throw runtime_error("cannot open the file " + filename);
  return file;
}

vector<string> split(const string &line) {
  istringstream stream(line);
  vector<string> items;
  for (string item; stream >> item;) items.push_back(item);
  return items;
}

// text of the input shown in an error message, limited because a damaged file can have huge words
string shown(const string &text) {
  return "'" + (text.size() > MAX_PRINTED_TEXT ? text.substr(0, MAX_PRINTED_TEXT) + "..." : text) + "'";
}

double toDouble(const string &item, const string &where) {
  size_t used = 0;
  double value = 0.0;
  try {
    value = stod(item, &used);
  } catch (const exception &) {
    used = 0;
  }
  // non-finite text such as "nan" is also rejected
  if (used == 0 || used != item.size() || item.find_first_of("nN") != string::npos)
    throw runtime_error(where + ": invalid number " + shown(item));
  return value;
}

int toCount(const string &line, const string &where) {
  const vector<string> items = split(line);
  const double value = items.empty() ? 0.0 : toDouble(items[0], where);
  if (value < 1.0 || value > 2.0e9 || value != floor(value))
    throw runtime_error(where + ": invalid number of atoms or parameters");
  return (int)value;
}

string lineOf(const string &filename, int number) { return filename + ", line " + to_string(number); }

/*
 * Element of a PQR atom name. CA, CD, NE, HG... are carbon, nitrogen and hydrogen atoms of the
 * residues, so two letter elements are only recognized when they are not ambiguous or when the
 * residue is the ion itself (e.g. atom CA of the residue CA).
 */
string pqrElement(const string &name, const string &residue) {
  const auto letters = [](const string &text) {
    string out;
    for (char ch : text) {
      if (isalpha((unsigned char)ch)) out += (char)toupper((unsigned char)ch);
      else if (!out.empty()) break;
    }
    return out;
  };
  const string atom = letters(name);
  if (atom.empty()) return name;
  if (atom.size() >= 2) {
    const string two = atom.substr(0, 2);
    const string symbol = {two[0], (char)tolower((unsigned char)two[1])};
    for (const char *element : {"CL", "BR", "FE", "ZN", "MG", "MN", "SE", "SI", "LI"})
      if (two == element) return symbol;
    if (atom.size() == 2 && atom == letters(residue)) return symbol;
  }
  return atom.substr(0, 1);
}

} // namespace

MoleculeTarget::MoleculeTarget(const string &filename, unsigned int gas_buffer_flag, const string &user_ff,
                               unsigned int user_ff_flag)
    : gas_buffer_flag(gas_buffer_flag), user_ff_flag(user_ff_flag) {
  if (user_ff_flag) readUserFF(user_ff);
  else defaultFF();
  printFF();

  const size_t dot = filename.find_last_of('.');
  const string extension = dot == string::npos ? "" : filename.substr(dot + 1);
  if (extension == "pqr") readPQRfile(filename);
  else if (extension == "xyz") readXYZfile(filename);
  else if (extension == "mfj") readMFJfile(filename);
  else throw runtime_error(filename + ": only the pqr, xyz and mfj formats are supported");

  if (natoms == 0) throw runtime_error(filename + ": no atoms found");

  moveToCenterOfMass();
  calculateMoleculeRadius();
  setInertia();
  print();
}

void MoleculeTarget::readPQRfile(const string &filename) {
  ifstream infile = openFile(filename);
  string line;
  int number = 0, hetatm = 0;
  while (getline(infile, line)) {
    number++;
    if (line.compare(0, 6, "HETATM") == 0) hetatm++;
    if (line.compare(0, 4, "ATOM") != 0) continue;

    // ATOM serial name residue [chain] number x y z charge radius
    // the last five are read from the end because the chain is optional; with large serial
    // numbers the first two can be joined (ATOM100000)
    const vector<string> items = split(line);
    const string where = lineOf(filename, number);
    const size_t name = items[0] == "ATOM" ? 2 : 1;
    const size_t n = items.size();
    if (n < name + 8 || n > name + 9) throw runtime_error(where + ": invalid ATOM record");
    toDouble(items[n - 1], where); // radius, not used
    addAtom(user_ff_flag ? items[name] : pqrElement(items[name], items[name + 1]), toDouble(items[n - 5], where),
            toDouble(items[n - 4], where), toDouble(items[n - 3], where), toDouble(items[n - 2], where));
  }
  if (hetatm > 0)
    cout << "WARNING: " << hetatm << " HETATM records were ignored; rename them to ATOM to include them" << endl;
}

void MoleculeTarget::readXYZfile(const string &filename) {
  ifstream infile = openFile(filename);
  string line;
  getline(infile, line);
  const int expected = toCount(line, lineOf(filename, 1));
  getline(infile, line); // comment

  size_t columns = 0;
  for (int number = 3; getline(infile, line); number++) {
    const vector<string> items = split(line);
    const string where = lineOf(filename, number);
    if (items.empty()) {
      if (natoms == expected) continue; // blank lines at the end
      throw runtime_error(where + ": blank line before the last atom");
    }
    if (natoms == expected) throw runtime_error(where + ": more atoms than the number given in the first line");
    if (columns == 0) columns = items.size();
    if ((items.size() != 4 && items.size() != 5) || items.size() != columns)
      throw runtime_error(where + ": expected 4 (symbol x y z) or 5 (symbol x y z charge) columns in every line");
    addAtom(items[0], toDouble(items[1], where), toDouble(items[2], where), toDouble(items[3], where),
            columns == 5 ? toDouble(items[4], where) : 0.0);
  }
  if (natoms != expected) throw runtime_error(filename + ": fewer atoms than the number given in the first line");
}

void MoleculeTarget::readMFJfile(const string &filename) {
  /*
  format mfj compatible with mobcal

  anthracene_631G++dp_pop  <- name
  1                        <- numbers of conformations
  24                       <- numbers of atoms
  ang                      <- distance in angstrons
  calc                     <- include partial charges (none: without charges)
  1.0000                   <- scaling factor of the coordinates, 1.0 by default
  1.23300      0.72100      0.00000  12       .100860      <- x y z atomic-mass charge
  1.23300     -0.72100      0.00000  12       .138843
  */
  ifstream infile = openFile(filename);
  string line;
  string header[6];
  for (string &item : header)
    if (!getline(infile, item)) throw runtime_error(filename + ": incomplete mfj header");
  const auto word = [&](int i) {
    const vector<string> items = split(header[i]);
    return items.empty() ? string() : items[0];
  };

  if (toCount(header[1], lineOf(filename, 2)) > 1)
    cout << "WARNING: only the first conformation of " << filename << " is used" << endl;
  const int expected = toCount(header[2], lineOf(filename, 3));
  if (word(3) != "ang") throw runtime_error(lineOf(filename, 4) + ": the units must be 'ang'");
  if (word(4) != "calc" && word(4) != "none")
    throw runtime_error(lineOf(filename, 5) + ": the charge option must be 'calc' or 'none'");
  const size_t columns = word(4) == "calc" ? 5 : 4;
  const double scaling = toDouble(word(5), lineOf(filename, 6));
  if (scaling <= 0.0) throw runtime_error(lineOf(filename, 6) + ": the scaling factor must be positive");

  for (int i = 0; i < expected; i++) {
    const string where = lineOf(filename, 7 + i);
    if (!getline(infile, line)) throw runtime_error(where + ": missing atoms");
    const vector<string> items = split(line);
    if (items.size() < columns) throw runtime_error(where + ": expected " + to_string(columns) + " columns");
    addAtom(elementChem((int)lround(toDouble(items[3], where))), scaling * toDouble(items[0], where),
            scaling * toDouble(items[1], where), scaling * toDouble(items[2], where),
            columns == 5 ? toDouble(items[4], where) : 0.0);
  }
}

void MoleculeTarget::readUserFF(const string &user_ff) {
  ifstream userfile = openFile(user_ff);
  string line;
  getline(userfile, line);
  nparameters = toCount(line, lineOf(user_ff, 1));
  getline(userfile, line); // comment

  for (int i = 0; i < nparameters; i++) {
    const string where = lineOf(user_ff, 3 + i);
    getline(userfile, line);
    const vector<string> items = split(line);
    if (!userfile || items.size() < 4) throw runtime_error(where + ": expected symbol, mass, epsilon and sigma");
    user_atomName.push_back(items[0]);
    user_m.push_back(toDouble(items[1], where));
    user_eps.push_back(toDouble(items[2], where));
    user_sig.push_back(toDouble(items[3], where));
  }
}

void MoleculeTarget::defaultFF() {
string carbon = "C";
string nitrogen = "N";
string hydrogen = "H";
string oxygen = "O";
string sulfur = "S";
string phosphorus = "P";
string fluorine = "F";
string potasium  = "K";

// for hellium
if (gas_buffer_flag == 1) {
  nparameters = 5;
  user_atomName.resize(nparameters);
  user_m.resize(nparameters);
  user_eps.resize(nparameters);
  user_sig.resize(nparameters);

  user_atomName[0] = carbon;
  user_m[0] = 12.011;
  user_eps[0] = 0.0309;
  user_sig[0] = 3.043;

  user_atomName[1] = nitrogen;
  user_m[1] = 14.007;
  user_eps[1] = 0.0309;
  user_sig[1] = 3.043;

  user_atomName[2] = hydrogen;
  user_m[2] = 1.008;
  user_eps[2] = 0.0150;
  user_sig[2] = 2.38;

  user_atomName[3] = oxygen;
  user_m[3] = 15.999;
  user_eps[3] = 0.0309;
  user_sig[3] = 3.043;

  user_atomName[4] = sulfur;
  user_m[4] = 32.06;
  user_eps[4] = 0.0311;
  user_sig[4] = 3.5;
// for nitrogen  
} else if (gas_buffer_flag == 2) {
  nparameters = 7;
  user_atomName.resize(nparameters);
  user_m.resize(nparameters);
  user_eps.resize(nparameters);
  user_sig.resize(nparameters);

  user_atomName[0] = carbon;
  user_m[0] = 12.011;
  user_eps[0] = 0.0824736;
  user_sig[0] = 3.2255;

  user_atomName[1] = nitrogen;
  user_m[1] = 14.007;
  user_eps[1] = 0.0758527;
  user_sig[1] = 3.5719;

  user_atomName[2] = hydrogen;
  user_m[2] = 1.008;
  user_eps[2] = 0.0362711;
  user_sig[2] = 1.8986;

  user_atomName[3] = oxygen;
  user_m[3] = 15.999;
  user_eps[3] = 0.062323;
  user_sig[3] = 3.0750;

  user_atomName[4] = sulfur;
  user_m[4] = 32.06;
  user_eps[4] = 0.138032;
  user_sig[4] = 3.4237;

  user_atomName[5] = phosphorus;
  user_m[5] = 30.9738;
  user_eps[5] = 0.145372;
  user_sig[5] = 3.47;

  user_atomName[6] = fluorine;
  user_m[6] = 18.9984;
  user_eps[6] = 0.04649;
  user_sig[6] = 3.1285;
} else if (gas_buffer_flag == 3 || gas_buffer_flag == 4) {
// universal force field lennard-jones parameters
  nparameters = 6;
  user_atomName.resize(nparameters);
  user_m.resize(nparameters);
  user_eps.resize(nparameters);
  user_sig.resize(nparameters);
  //  C - C ϵ =   52.83807 K, σ =    3.43085 Å
  user_atomName[0] = carbon;
  user_m[0] = 12.011;
  user_eps[0] = 0.10499;
  user_sig[0] = 3.43085;
  //  N - N ϵ =   34.72216 K, σ =    3.26069 Å
  user_atomName[1] = nitrogen;
  user_m[1] = 14.007;
  user_eps[1] = 0.06899;
  user_sig[1] = 3.26069;
  //  H - H ϵ =   22.14167 K, σ =    2.57113 Å
  user_atomName[2] = hydrogen;
  user_m[2] = 1.008;
  user_eps[2] = 0.04399;
  user_sig[2] = 2.57113;
  // O - O ϵ =   30.19318 K, σ =    3.11815 Å
  user_atomName[3] = oxygen;
  user_m[3] = 15.999;
  user_eps[3] = 0.05999;
  user_sig[3] = 3.11815;
  // S - S ϵ =  137.88220 K, σ =    3.59478 Å
  user_atomName[4] = sulfur;
  user_m[4] = 32.06;
  user_eps[4] = 0.27399;
  user_sig[4] = 3.59478;
  // P - P ϵ =  153.48201 K, σ =    3.69456 Å
  user_atomName[5] = phosphorus;
  user_m[5] = 30.9738;
  user_eps[5] = 0.30499;
  user_sig[5] = 3.69456;
} else if (gas_buffer_flag == 5) {
  // imos co2 lennard-jones parameters
  nparameters = 7;
  user_atomName.resize(nparameters);
  user_m.resize(nparameters);
  user_eps.resize(nparameters);
  user_sig.resize(nparameters);

  user_atomName[0] = carbon;
  user_m[0] = 12.011;
  user_eps[0] = 0.09759;
  user_sig[0] = 3.58140;

  user_atomName[1] = nitrogen;
  user_m[1] = 14.007;
  user_eps[1] = 0.05579;
  user_sig[1] = 3.25500;

  user_atomName[2] = hydrogen;
  user_m[2] = 1.008;
  user_eps[2] = 0.01892;
  user_sig[2] = 1.24090;

  user_atomName[3] = oxygen;
  user_m[3] = 15.999;
  user_eps[3] = 0.08279;
  user_sig[3] = 4.39200;

  user_atomName[4] = sulfur;
  user_m[4] = 32.06;
  user_eps[4] = 0.05999;
  user_sig[4] = 3.50000;

  user_atomName[5] = phosphorus;
  user_m[5] = 30.9738;
  user_eps[5] = 0.05999;
  user_sig[5] = 3.50000;

  user_atomName[6] = potasium;
  user_m[6] = 39.0983;
  user_eps[6] = 0.05999;
  user_sig[6] = 3.50000;
} 
 
}

// add an atom with the force field parameters of its type
void MoleculeTarget::addAtom(const string &type, double xi, double yi, double zi, double qi) {
  const auto found = find(user_atomName.begin(), user_atomName.end(), type);
  if (found == user_atomName.end())
    throw runtime_error("atom type " + shown(type) + " not found in the " +
                        (user_ff_flag ? "user force field" : "default force field of this gas"));
  const size_t i = found - user_atomName.begin();

  // The parameters of He, N2 and co2 are already those of the pair. For CO2 and Ar they are combined
  // with those of the gas: geometric mean of epsilon and arithmetic mean of sigma.
  double eps = user_eps[i], sig = user_sig[i], eps_central = 0.0, sig_central = 0.0;
  if (gas_buffer_flag == 3) {
    // carbon
    eps_central = sqrt(user_eps[i] * 0.055);
    sig_central = 0.5 * (user_sig[i] + 2.757);
    // oxygen
    eps = sqrt(user_eps[i] * 0.159);
    sig = 0.5 * (user_sig[i] + 3.033);
  } else if (gas_buffer_flag == 4) {
    eps = sqrt(user_eps[i] * 0.185);
    sig = 0.5 * (user_sig[i] + 3.446);
  }

  atomName.push_back(type);
  x.push_back(xi);
  y.push_back(yi);
  z.push_back(zi);
  q.push_back(qi);
  m.push_back(user_m[i]);
  lj1.push_back(4.0 * eps * pow(sig, 6));
  lj2.push_back(4.0 * eps * pow(sig, 12));
  lj1_central.push_back(4.0 * eps_central * pow(sig_central, 6));
  lj2_central.push_back(4.0 * eps_central * pow(sig_central, 12));
  mass += user_m[i];
  Q += qi;
  natoms++;
}

void MoleculeTarget::reorder(const vector<int> &order) {
  const auto apply = [&](auto &values) {
    auto sorted = values;
    for (size_t i = 0; i < order.size(); i++) sorted[i] = values[order[i]];
    values.swap(sorted);
  };
  apply(atomName);
  for (vector<double> *values : {&x, &y, &z, &q, &m, &lj1, &lj2, &lj1_central, &lj2_central}) apply(*values);
}

// element from the atomic mass of the mfj files, rounded to an integer
string MoleculeTarget::elementChem(int amui) {
  switch (amui) {
  case 1: return "H";
  case 12: return "C";
  case 14: return "N";
  case 16: return "O";
  case 19: return "F";
  case 23: return "Na";
  case 31: return "P";
  case 32: return "S";
  case 39: return "K";
  default: throw runtime_error("mfj file: unknown element with atomic mass " + to_string(amui));
  }
}

void MoleculeTarget::printFF() {
  cout << "*********************************************************" << endl;
  cout << "Force Field parameters: " << endl;
  cout << "*********************************************************" << endl;
  if (gas_buffer_flag == 3) {
    // force field parameter of Harris and Yung (1995)
    // site  epilson (K) epsilon (kcal/mol)  sigma (A)  q(e)
    //  C     28.129         0.055            2.757    0.6512    
    //  O     80.507         0.159            3.033   -0.3256
    cout << "Symbol  mass (amu)  epsilon (kcal/mol)  sigma(Angstroms) " << endl;
    for (int i = 0; i < nparameters; i++) {
      cout << user_atomName[i] << "-C  " << user_m[i] << "   " << sqrt(user_eps[i]*0.055) << "   " << 0.5*(user_sig[i]+2.757) << endl;    
    }
    for (int i = 0; i < nparameters; i++) {
      cout << user_atomName[i] << "-O  " << user_m[i] << "   " << sqrt(user_eps[i]*0.159) << "   " << 0.5*(user_sig[i]+3.033) << endl;    
    }
  } else {
    cout << "Symbol  mass (amu)  epsilon (kcal/mol)  sigma(Angstroms) " << endl;
    for (int i = 0; i < nparameters; i++) {
      cout << user_atomName[i] << "   " << user_m[i] << "   " << user_eps[i] << "   " << user_sig[i] << endl;
    }
  }
}

void MoleculeTarget::moveToCenterOfMass() {
  double rcm[3] = {0.0, 0.0, 0.0};
  for (int i = 0; i < natoms; i++) {
    rcm[0] += m[i] * x[i];
    rcm[1] += m[i] * y[i];
    rcm[2] += m[i] * z[i];
  }
  for (int i = 0; i < natoms; i++) {
    x[i] -= rcm[0] / mass;
    y[i] -= rcm[1] / mass;
    z[i] -= rcm[2] / mass;
  }
}

void MoleculeTarget::calculateMoleculeRadius() {
  for (int i = 0; i < natoms; i++)
    moleculeRadius = max(moleculeRadius, sqrt(x[i] * x[i] + y[i] * y[i] + z[i] * z[i]));
}

/*
 * Rotate the molecule to its principal axes of inertia, with the longest extent along Z. The
 * inertia tensor is diagonalized by Jacobi rotations, which always give an orthogonal matrix,
 * also for linear, planar and symmetric molecules.
 */
void MoleculeTarget::setInertia() {
  double A[3][3] = {}, V[3][3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  for (int i = 0; i < natoms; i++) {
    const double r[3] = {x[i], y[i], z[i]};
    const double r2 = r[0] * r[0] + r[1] * r[1] + r[2] * r[2];
    for (int a = 0; a < 3; a++)
      for (int b = 0; b < 3; b++) A[a][b] += m[i] * ((a == b ? r2 : 0.0) - r[a] * r[b]);
  }
  copy(&A[0][0], &A[0][0] + 9, &inertia[0][0]);

  const double small = 1.0e-14 * (A[0][0] + A[1][1] + A[2][2]);
  for (int sweep = 0; sweep < 50; sweep++) {
    if (abs(A[0][1]) + abs(A[0][2]) + abs(A[1][2]) <= small) break;
    for (int p = 0; p < 2; p++) {
      for (int k = p + 1; k < 3; k++) {
        if (abs(A[p][k]) <= 1.0e-3 * small) continue;
        const double theta = 0.5 * (A[k][k] - A[p][p]) / A[p][k];
        const double t = (theta >= 0.0 ? 1.0 : -1.0) / (abs(theta) + sqrt(theta * theta + 1.0));
        const double c = 1.0 / sqrt(t * t + 1.0), s = t * c;
        for (int i = 0; i < 3; i++) { // A <- A J
          const double aip = A[i][p], aik = A[i][k];
          A[i][p] = c * aip - s * aik;
          A[i][k] = s * aip + c * aik;
        }
        for (int i = 0; i < 3; i++) { // A <- J^T A, rows of V are the eigenvectors
          const double api = A[p][i], aki = A[k][i];
          A[p][i] = c * api - s * aki;
          A[k][i] = s * api + c * aki;
          const double vpi = V[p][i], vki = V[k][i];
          V[p][i] = c * vpi - s * vki;
          V[k][i] = s * vpi + c * vki;
        }
      }
    }
  }
  // proper rotation: the third axis is the cross product of the first two
  for (int i = 0; i < 3; i++) V[2][i] = V[0][(i + 1) % 3] * V[1][(i + 2) % 3] - V[0][(i + 2) % 3] * V[1][(i + 1) % 3];

  double extent[3] = {0.0, 0.0, 0.0};
  for (int i = 0; i < natoms; i++)
    for (int a = 0; a < 3; a++) extent[a] = max(extent[a], abs(V[a][0] * x[i] + V[a][1] * y[i] + V[a][2] * z[i]));

  // cyclic permutation of the axes, that is also a rotation, to set the longest extent along Z
  const int longest = (int)(max_element(extent, extent + 3) - extent);
  for (int a = 0; a < 3; a++)
    for (int i = 0; i < 3; i++) inertiaVectors[a][i] = V[(longest + 1 + a) % 3][i];

  for (int i = 0; i < natoms; i++) {
    const double r[3] = {x[i], y[i], z[i]};
    double *out[3] = {&x[i], &y[i], &z[i]};
    for (int a = 0; a < 3; a++)
      *out[a] = inertiaVectors[a][0] * r[0] + inertiaVectors[a][1] * r[1] + inertiaVectors[a][2] * r[2];
    maxX = max(maxX, abs(x[i]));
    maxY = max(maxY, abs(y[i]));
    maxZ = max(maxZ, abs(z[i]));
  }
}

void MoleculeTarget::print() {
  const auto printMatrix = [](const double(&matrix)[3][3]) {
    for (const auto &row : matrix) cout << "{  " << row[0] << "  " << row[1] << "  " << row[2] << "  }" << endl;
  };
  cout << "*********************************************************" << endl;
  cout << "MOLECULE:: orientation around the inertia principal axis " << endl;
  cout << "*********************************************************" << endl;
  cout << "Inertia matrix a.u. Ang^2: " << endl;
  printMatrix(inertia);
  cout << "Rotation matrix applied to molecule: " << endl;
  printMatrix(inertiaVectors);
  cout << "Molecule radius: " << moleculeRadius << " Ang " << endl;
}
