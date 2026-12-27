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

#ifndef MASSCCS_V1_MOLECULETARGET_H
#define MASSCCS_V1_MOLECULETARGET_H

#include <string>
#include <vector>

/*
 * Target molecule: atoms with their force field parameters, centered at the center of mass and
 * oriented along the principal axes of inertia. Invalid files throw std::runtime_error.
 */
class MoleculeTarget {
public:
  MoleculeTarget(const std::string &filename, unsigned int gas_buffer_flag, const std::string &user_ff,
                 unsigned int user_ff_flag);

  // new order of the atoms: order[i] is the current index of the atom that goes to i
  void reorder(const std::vector<int> &order);

  int natoms = 0;
  std::vector<std::string> atomName;
  std::vector<double> x, y, z, q, m;
  // Lennard-Jones coefficients 4*eps*sig^6 and 4*eps*sig^12 with the gas atoms (outer sites of
  // the linear gases) and with the central atom of CO2 (zero for the other gases)
  std::vector<double> lj1, lj2, lj1_central, lj2_central;

  double moleculeRadius = 0.0, mass = 0.0, Q = 0.0;
  double maxX = 0.0, maxY = 0.0, maxZ = 0.0;

private:
  unsigned int gas_buffer_flag;
  unsigned int user_ff_flag;
  double inertia[3][3];
  double inertiaVectors[3][3];

  int nparameters = 0;
  std::vector<std::string> user_atomName;
  std::vector<double> user_m, user_eps, user_sig;

  void readXYZfile(const std::string &filename);
  void readPQRfile(const std::string &filename);
  void readMFJfile(const std::string &filename);
  void readUserFF(const std::string &user_ff);
  void defaultFF();
  void printFF();
  void addAtom(const std::string &type, double xi, double yi, double zi, double qi);
  static std::string elementChem(int amui);

  void moveToCenterOfMass();
  void calculateMoleculeRadius();
  void setInertia();
  void print();
};

#endif // MASSCCS_V1_MOLECULETARGET_H
