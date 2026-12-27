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

#ifndef MASSCCS_V1_SYSTEM_H
#define MASSCCS_V1_SYSTEM_H

#include "Force.h"
#include "GasBuffer.h"
#include "Input.h"
#include "LinkedCell.h"
#include "MoleculeTarget.h"
#include "RandomNumber.h"
#include "Vec3.h"
#include <memory>

/*
 * Smallest ellipsoid, growing the three axes by the same amount from the given ones, that
 * contains the spheres of the given radius around all the target atoms.
 */
void enclosingEllipsoid(const MoleculeTarget &moleculeTarget, double radius, double &a, double &b, double &c);

// CCS calculation of a target molecule by the trajectory method
class System {
public:
  // runs the whole calculation; throws std::runtime_error when it is not possible
  explicit System(const char *inputFilename);

private:
  // the gas molecule: center of mass and, for linear gases, vector between the outer sites
  struct Probe {
    Vec3 r, v;
    Vec3 bond, bondVelocity;
  };

  // Free: does not cross the ellipsoid; LostEnergy: energy not conserved; LostSteps: MAX_STEPS reached
  enum class Outcome { Free, Scattered, LostEnergy, LostSteps };

  Input input;
  GasBuffer gas;
  std::unique_ptr<MoleculeTarget> moleculeTarget;
  std::unique_ptr<LinkedCell> linkedcell;
  std::unique_ptr<Force> force;
  Interactions interactions;

  double mu = 0.0;            // reduced mass, amu
  double a, b, c;             // ellipsoid axes
  double bmax;                // maximal impact parameter

  void setInteractions();
  void geometricEllipsoid();
  void calculateCCS();

  bool setup(RandomNumber &random, Probe &probe) const;
  Outcome run(const Probe &initial, double &cosChi) const;
  double kineticEnergy(const Probe &probe) const;
};

#endif // MASSCCS_V1_SYSTEM_H
