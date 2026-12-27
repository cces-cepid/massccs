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

#include "headers/LinkedCell.h"
#include <algorithm>
#include <array>
#include <iostream>
#include <stdexcept>

using namespace std;

LinkedCell::LinkedCell(MoleculeTarget &moleculeTarget, double a, double b, double c, double cellSize, double range)
    : cellSize(cellSize) {
  // number of cells for each axis
  const double nx = ceil(2.0 * a / cellSize), ny = ceil(2.0 * b / cellSize), nz = ceil(2.0 * c / cellSize);
  if (nx * ny * nz > 1.0e9) throw runtime_error("too many linked-cells: check the cutoffs and the coordinates");
  Nx = (int)nx;
  Ny = (int)ny;
  Nz = (int)nz;
  Ncells = Nx * Ny * Nz;

  // simulation box
  lx = Nx * cellSize;
  ly = Ny * cellSize;
  lz = Nz * cellSize;

  sortAtoms(moleculeTarget);
  calculateNeighbors(range);
  print();
}

int LinkedCell::cellIndex(const Vec3 &pos) const {
  // every axis is tested: the linear index alone can be valid for a position outside of the box
  const double xi = pos.x + 0.5 * lx, yi = pos.y + 0.5 * ly, zi = pos.z + 0.5 * lz;
  if (!(xi >= 0.0 && xi < lx && yi >= 0.0 && yi < ly && zi >= 0.0 && zi < lz)) return -1;
  const int i = min((int)(xi / cellSize), Nx - 1);
  const int j = min((int)(yi / cellSize), Ny - 1);
  const int k = min((int)(zi / cellSize), Nz - 1);
  return k + Nz * (j + Ny * i);
}

// sort the target atoms by cell
void LinkedCell::sortAtoms(MoleculeTarget &mol) {
  const int natoms = mol.natoms;
  vector<int> cell(natoms);
  first.assign(Ncells + 1, 0);
  for (int i = 0; i < natoms; i++) {
    cell[i] = cellIndex({mol.x[i], mol.y[i], mol.z[i]});
    if (cell[i] < 0) throw runtime_error("target atom outside of the ellipsoid box");
    first[cell[i] + 1]++;
  }
  for (int c = 0; c < Ncells; c++) first[c + 1] += first[c];

  // counting sort: the atoms of a cell are contiguous in memory
  vector<int> next(first.begin(), first.end() - 1), order(natoms);
  for (int i = 0; i < natoms; i++) order[next[cell[i]]++] = i;
  mol.reorder(order);

  // box of the atoms, smaller than the cell: more cells can be skipped by distance
  boxes.resize(Ncells);
  for (int c = 0; c < Ncells; c++) {
    if (first[c] == first[c + 1]) continue;
    filled.push_back(c);
    const vector<double> *pos[3] = {&mol.x, &mol.y, &mol.z};
    for (int d = 0; d < 3; d++) {
      const auto range = minmax_element(pos[d]->begin() + first[c], pos[d]->begin() + first[c + 1]);
      boxes[c].lo[d] = *range.first;
      boxes[c].hi[d] = *range.second;
    }
  }
}

// filled cells around each cell, at a distance smaller than the range
void LinkedCell::calculateNeighbors(double range) {
  if (range <= 0.0) return;

  const int n = (int)ceil(range / cellSize);
  const auto gap = [&](int d) { return max(abs(d) - 1, 0) * cellSize; };
  vector<array<int, 3>> offsets;
  for (int i = -n; i <= n; i++)
    for (int j = -n; j <= n; j++)
      for (int k = -n; k <= n; k++)
        if (gap(i) * gap(i) + gap(j) * gap(j) + gap(k) * gap(k) < range * range) offsets.push_back({i, j, k});

  neighborsStart.assign(Ncells + 1, 0);
  int cell = 0;
  for (int i = 0; i < Nx; i++) {
    for (int j = 0; j < Ny; j++) {
      for (int k = 0; k < Nz; k++) {
        for (const auto &o : offsets) {
          const int ni = i + o[0], nj = j + o[1], nk = k + o[2];
          if (ni < 0 || ni >= Nx || nj < 0 || nj >= Ny || nk < 0 || nk >= Nz) continue;
          const int neighbor = nk + Nz * (nj + Ny * ni);
          if (first[neighbor] != first[neighbor + 1]) neighbors.push_back(neighbor);
        }
        neighborsStart[++cell] = neighbors.size();
      }
    }
  }
}

// print information
void LinkedCell::print() const {
  int maximum = 0, minimum = first[Ncells];
  for (int c : filled) {
    maximum = max(maximum, first[c + 1] - first[c]);
    minimum = min(minimum, first[c + 1] - first[c]);
  }

  cout << "*********************************************************" << endl;
  cout << "Linked-cell: " << endl;
  cout << "Numbers of cells: " << Ncells << endl;
  cout << "Nx: " << Nx << " Ny: " << Ny << " Nz: " << Nz << endl;
  cout << "Filled cells: " << filled.size() << endl;
  cout << "Empty cells: " << Ncells - filled.size() << endl;
  cout << "Average atoms per cell: " << (float)first[Ncells] / (float)filled.size() << endl;
  cout << "Maximum atoms per cell: " << maximum << endl;
  cout << "Minimum atoms per cell: " << minimum << endl;
  cout << "Simulation box: " << endl;
  cout << "lx: " << lx << " Ang" << endl;
  cout << "ly: " << ly << " Ang" << endl;
  cout << "lz: " << lz << " Ang" << endl;
}
