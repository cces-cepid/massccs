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

#ifndef MASSCCS_V1_LINKEDCELL_H
#define MASSCCS_V1_LINKEDCELL_H

#include "MoleculeTarget.h"
#include "Vec3.h"
#include <cstddef>
#include <vector>

/*
 * Linked-cell list. The target atoms are sorted by cell, so the atoms of the cell c are
 * [first[c], first[c+1]).
 */
class LinkedCell {
public:
  // range: largest cutoff in use, 0 when no neighbor list is needed
  LinkedCell(MoleculeTarget &moleculeTarget, double a, double b, double c, double cellSize, double range);

  struct Box {
    double lo[3], hi[3];
  };

  // cell of the position, or -1 outside of the simulation box
  int cellIndex(const Vec3 &pos) const;

  // squared distance from the position to the atoms bounding box of the cell
  double distance2(const Vec3 &pos, int cell) const {
    const Box &box = boxes[cell];
    const double p[3] = {pos.x, pos.y, pos.z};
    double d2 = 0.0;
    for (int i = 0; i < 3; i++) {
      const double below = box.lo[i] - p[i], above = p[i] - box.hi[i];
      const double d = below > above ? below : above;
      if (d > 0.0) d2 += d * d;
    }
    return d2;
  }

  int Nx, Ny, Nz, Ncells;
  double lx, ly, lz;                      // box lengths
  std::vector<int> first;                 // first atom of each cell, size Ncells + 1
  std::vector<Box> boxes;                 // bounding box of the atoms of each cell
  std::vector<int> filled;                // cells with atoms
  std::vector<std::size_t> neighborsStart;// neighbors of c: [neighborsStart[c], neighborsStart[c+1])
  std::vector<int> neighbors;             // filled cells that can have atoms within the range

private:
  double cellSize;

  void sortAtoms(MoleculeTarget &moleculeTarget);
  void calculateNeighbors(double range);
  void print() const;
};

#endif // MASSCCS_V1_LINKEDCELL_H
