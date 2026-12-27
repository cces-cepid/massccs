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

#ifndef MASSCCS_V1_FORCE_H
#define MASSCCS_V1_FORCE_H

#include "GasBuffer.h"
#include "LinkedCell.h"
#include "MoleculeTarget.h"
#include "Vec3.h"

// Interactions really applied, besides the Lennard-Jones one
struct Interactions {
  bool coulomb = false;    // charges of the gas (linear gases only)
  bool induced = false;    // ion-induced dipole
  bool shortCutoff = true; // cut the Lennard-Jones interaction
  bool longCutoff = true;  // cut the coulomb and induced dipole interactions
  double ljCutoff = 0.0;   // Ang
  double coulCutoff = 0.0; // Ang
  double alpha = 0.0;      // polarizability, kcal.Ang^4/(mol.e^2)

  bool longRange() const { return coulomb || induced; }
  // all the forces are zero beyond range()
  bool finite() const { return shortCutoff && (longCutoff || !longRange()); }
  double range() const { return longRange() && coulCutoff > ljCutoff ? coulCutoff : ljCutoff; }
};

class Force {
public:
  Force(const MoleculeTarget &moleculeTarget, const LinkedCell &linkedcell, const GasBuffer &gas,
        const Interactions &interactions);

  /*
   * Potential energy (kcal/mol) of the gas at the position r. For linear gases bond is the
   * vector from the second to the first outer site.
   * f: total force; fbond: difference between the forces on the first and second outer sites
   */
  double compute(const Vec3 &r, const Vec3 &bond, Vec3 &f, Vec3 &fbond) const;

private:
  struct Kernel; // interaction of one gas site with a range of target atoms

  template <bool LJ, bool COUL, bool IND>
  double site(const Vec3 &r, double charge, const double *lj1, const double *lj2, Vec3 &f) const;
  double select(bool lj, bool coul, bool ind, const Vec3 &r, double charge, const double *lj1, const double *lj2,
                Vec3 &f) const;

  const MoleculeTarget &mol;
  const LinkedCell &cells;
  const GasBuffer &gas;
  Interactions inter;
  // constants of the cutoffs; without cutoff the radius is huge and the shifts are zero
  double ljCut2, coulCut2, rc6inv, rc3inv, coulShift0, coulShift2;
};

#endif // MASSCCS_V1_FORCE_H
