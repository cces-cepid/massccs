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

#include "headers/Force.h"
#include "headers/Constants.h"
#include <algorithm>

Force::Force(const MoleculeTarget &moleculeTarget, const LinkedCell &linkedcell, const GasBuffer &gas,
             const Interactions &interactions)
    : mol(moleculeTarget), cells(linkedcell), gas(gas), inter(interactions) {
  // not infinity: -ffast-math assumes finite numbers
  ljCut2 = coulCut2 = 1.0e300;
  rc6inv = rc3inv = coulShift0 = coulShift2 = 0.0;
  if (inter.shortCutoff) {
    ljCut2 = inter.ljCutoff * inter.ljCutoff;
    rc6inv = 1.0 / (ljCut2 * ljCut2 * ljCut2);
  }
  if (inter.longCutoff) {
    coulCut2 = inter.coulCutoff * inter.coulCutoff;
    rc3inv = 1.0 / (coulCut2 * inter.coulCutoff);
    coulShift0 = -1.5 / inter.coulCutoff;
    coulShift2 = 0.5 * rc3inv;
  }
}

/*
 * One gas site against the target atoms [begin, end):
 *  - Lennard-Jones, with the potential shifted to zero at the cutoff
 *  - coulomb, q/r shifted so that the energy and the force are zero at the cutoff
 *  - field E and its gradient, with the same shift, for the ion-induced dipole
 */
struct Force::Kernel {
  Vec3 r;
  double charge; // site charge in kcal.Ang/(mol.e)
  const double *x, *y, *z, *q, *lj1, *lj2;
  double ljCut2, coulCut2, rc6inv, rc3inv, coulShift0, coulShift2;

  double fx = 0.0, fy = 0.0, fz = 0.0, U = 0.0;
  double Ex = 0.0, Ey = 0.0, Ez = 0.0;
  double Exx = 0.0, Eyy = 0.0, Ezz = 0.0, Exy = 0.0, Exz = 0.0, Eyz = 0.0;

  // CUT: skip the atoms out of range; it is faster than vectorizing, as most of them are
  template <bool LJ, bool COUL, bool IND, bool CUT> void add(int begin, int end) {
    double fx = 0.0, fy = 0.0, fz = 0.0, U = 0.0, Ex = 0.0, Ey = 0.0, Ez = 0.0;
    double Exx = 0.0, Eyy = 0.0, Ezz = 0.0, Exy = 0.0, Exz = 0.0, Eyz = 0.0;
    const double range2 = !(COUL || IND) ? ljCut2 : !LJ ? coulCut2 : std::max(ljCut2, coulCut2);

    // clang-format off
    const auto atom = [&](int j, double &fx, double &fy, double &fz, double &U, double &Ex, double &Ey, double &Ez,
                          double &Exx, double &Eyy, double &Ezz, double &Exy, double &Exz, double &Eyz)
        __attribute__((always_inline)) {
      const double dx = r.x - x[j], dy = r.y - y[j], dz = r.z - z[j];
      const double r2 = dx * dx + dy * dy + dz * dz;
      if constexpr (CUT) if (r2 >= range2) return;
      const double r2inv = 1.0 / r2;
      double fr = 0.0; // force divided by the distance
      if constexpr (LJ) {
        const double in = r2 < ljCut2 ? 1.0 : 0.0;
        const double r6inv = r2inv * r2inv * r2inv;
        fr += in * r6inv * (12.0 * lj2[j] * r6inv - 6.0 * lj1[j]) * r2inv;
        U += in * (r6inv * (lj2[j] * r6inv - lj1[j]) - rc6inv * (lj2[j] * rc6inv - lj1[j]));
      }
      if constexpr (COUL || IND) {
        const double qj = r2 < coulCut2 ? q[j] : 0.0;
        const double rinv = std::sqrt(r2inv);
        const double g = qj * (rinv * r2inv - rc3inv);
        if constexpr (COUL) {
          fr += charge * g;
          U += charge * qj * (rinv + coulShift0 + coulShift2 * r2);
        }
        if constexpr (IND) {
          const double h = -3.0 * qj * rinv * r2inv * r2inv;
          Ex += dx * g; Ey += dy * g; Ez += dz * g;
          Exx += g + dx * dx * h; Eyy += g + dy * dy * h; Ezz += g + dz * dz * h;
          Exy += dx * dy * h; Exz += dx * dz * h; Eyz += dy * dz * h;
        }
      }
      fx += fr * dx; fy += fr * dy; fz += fr * dz;
    };

    if constexpr (CUT) {
      // the early return makes the vectorized loop slower: it computes all the atoms, also those
      // out of range (the pragma exists since GCC 14)
#if defined(__GNUC__) && !defined(__clang__) && __GNUC__ >= 14
      #pragma GCC novector
#endif
      for (int j = begin; j < end; j++)
        atom(j, fx, fy, fz, U, Ex, Ey, Ez, Exx, Eyy, Ezz, Exy, Exz, Eyz);
    } else {
      #pragma omp simd reduction(+:fx,fy,fz,U,Ex,Ey,Ez,Exx,Eyy,Ezz,Exy,Exz,Eyz)
      for (int j = begin; j < end; j++)
        atom(j, fx, fy, fz, U, Ex, Ey, Ez, Exx, Eyy, Ezz, Exy, Exz, Eyz);
    }

    this->fx += fx; this->fy += fy; this->fz += fz; this->U += U;
    this->Ex += Ex; this->Ey += Ey; this->Ez += Ez;
    this->Exx += Exx; this->Eyy += Eyy; this->Ezz += Ezz;
    this->Exy += Exy; this->Exz += Exz; this->Eyz += Eyz;
    // clang-format on
  }
};

template <bool LJ, bool COUL, bool IND>
double Force::site(const Vec3 &r, double charge, const double *lj1, const double *lj2, Vec3 &f) const {
  Kernel k{r,      charge * KCOUL, mol.x.data(), mol.y.data(), mol.z.data(), mol.q.data(), lj1,       lj2,
           ljCut2, coulCut2,       rc6inv,       rc3inv,       coulShift0,   coulShift2};

  if (!inter.finite()) {
    k.template add<LJ, COUL, IND, false>(0, mol.natoms);
  } else {
    // skip the cells whose atoms are all beyond the cutoff, and the Lennard-Jones terms of those
    // that are only in the range of the coulomb and induced dipole interactions
    const auto addCell = [&](int c) {
      const double d2 = cells.distance2(r, c);
      if (LJ && d2 < ljCut2) k.template add<LJ, COUL, IND, true>(cells.first[c], cells.first[c + 1]);
      else if ((COUL || IND) && d2 < coulCut2) k.template add<false, COUL, IND, true>(cells.first[c], cells.first[c + 1]);
    };
    const int index = cells.cellIndex(r);
    if (index >= 0) {
      for (std::size_t i = cells.neighborsStart[index]; i < cells.neighborsStart[index + 1]; i++)
        addCell(cells.neighbors[i]);
    } else { // outside of the box there is no neighbor list
      for (int c : cells.filled) addCell(c);
    }
  }

  f = {k.fx, k.fy, k.fz};
  // ion-induced dipole: U = -alpha E^2/2 with the total field, so it is added after the sum
  if constexpr (IND) {
    f += inter.alpha * Vec3(k.Ex * k.Exx + k.Ey * k.Exy + k.Ez * k.Exz, k.Ex * k.Exy + k.Ey * k.Eyy + k.Ez * k.Eyz,
                            k.Ex * k.Exz + k.Ey * k.Eyz + k.Ez * k.Ezz);
    k.U -= 0.5 * inter.alpha * (k.Ex * k.Ex + k.Ey * k.Ey + k.Ez * k.Ez);
  }
  return k.U;
}

// run time options to the kernel compiled for them, without tests inside of the loops
double Force::select(bool lj, bool coul, bool ind, const Vec3 &r, double charge, const double *lj1, const double *lj2,
                     Vec3 &f) const {
  switch ((lj ? 4 : 0) + (coul ? 2 : 0) + (ind ? 1 : 0)) {
  case 1: return site<false, false, true>(r, charge, lj1, lj2, f);
  case 2: return site<false, true, false>(r, charge, lj1, lj2, f);
  case 3: return site<false, true, true>(r, charge, lj1, lj2, f);
  case 4: return site<true, false, false>(r, charge, lj1, lj2, f);
  case 5: return site<true, false, true>(r, charge, lj1, lj2, f);
  case 6: return site<true, true, false>(r, charge, lj1, lj2, f);
  case 7: return site<true, true, true>(r, charge, lj1, lj2, f);
  default: f = Vec3(); return 0.0;
  }
}

double Force::compute(const Vec3 &r, const Vec3 &bond, Vec3 &f, Vec3 &fbond) const {
  const double *lj1 = mol.lj1.data(), *lj2 = mol.lj2.data();
  if (!gas.linear) return select(true, false, inter.induced, r, 0.0, lj1, lj2, f);

  // the polarizability is isotropic and placed on the central site
  Vec3 f1, f2;
  double U = select(gas.centralLJ, inter.coulomb, inter.induced, r, gas.centralCharge, mol.lj1_central.data(),
                    mol.lj2_central.data(), f);
  U += select(true, inter.coulomb, false, r + 0.5 * bond, gas.outerCharge, lj1, lj2, f1);
  U += select(true, inter.coulomb, false, r - 0.5 * bond, gas.outerCharge, lj1, lj2, f2);
  f += f1 + f2;
  fbond = f1 - f2;
  return U;
}
