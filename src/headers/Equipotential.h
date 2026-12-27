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

#ifndef MASSCCS_V1_EQUIPOTENTIAL_H
#define MASSCCS_V1_EQUIPOTENTIAL_H

#include "Force.h"
#include "GasBuffer.h"
#include "MoleculeTarget.h"
#include "Vec3.h"
#include <vector>

// Ellipsoid fitted to the surface where the interaction becomes negligible ("Equipotential": "yes")
class Equipotential {
private:
  const MoleculeTarget &mol;
  const GasBuffer &gas;
  Interactions inter;
  std::vector<Vec3> boundryPoints;
  double aUncert, bUncert, cUncert, rmsd;
  double cov_aa, cov_bb, cov_cc, cov_ab, cov_ac, cov_bc;
  double avgAxes, avgAxesUncert;
  double surfArea, surfAreaUncert;
  double enlargeAmount;
  double Ek_min;

  void equipotentialpoints();
  void ellipsoid();
  void print();
  void enlargeEllipsoidBoundry();
  double potential(const Vec3 &pos) const;

public:
  Equipotential(const MoleculeTarget &moleculeTarget, const GasBuffer &gas, const Interactions &interactions,
                double temperature, double mu);

  double a = 0.0, b = 0.0, c = 0.0; // axes of ellipsoid
};

#endif // MASSCCS_V1_EQUIPOTENTIAL_H
