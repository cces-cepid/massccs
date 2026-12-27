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

// Tests of the forces, the linked-cell, the ellipsoid, the orientation and the random numbers
#include "Constants.h"
#include "Force.h"
#include "RandomNumber.h"
#include "System.h"
#include <algorithm>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using namespace std;

static int failures = 0;

static void check(bool ok, const string &name) {
  if (!ok) failures++;
  fprintf(stderr, "%s %s\n", ok ? "ok  " : "FAIL", name.c_str());
}

static MoleculeTarget load(const string &file, unsigned int gas) {
  ostringstream silent;
  streambuf *old = cout.rdbuf(silent.rdbuf());
  MoleculeTarget mol(file, gas, "", 0);
  cout.rdbuf(old);
  return mol;
}

static MoleculeTarget fromText(const string &atoms, int natoms, unsigned int gas) {
  const string file = "test_core_tmp.xyz";
  ofstream(file) << natoms << "\ntest\n" << atoms;
  MoleculeTarget mol = load(file, gas);
  remove(file.c_str());
  return mol;
}

// 60 atoms along a line of 80 Ang, not aligned with the axes
static MoleculeTarget rod(unsigned int gas) {
  ostringstream text;
  for (int i = 0; i < 60; i++)
    text << "C " << 1.0 * i << " " << 0.8 * i + (i % 2) << " " << 0.5 * i + (i % 3) << " " << 0.05 << "\n";
  return fromText(text.str(), 60, gas);
}

static LinkedCell makeCells(MoleculeTarget &mol, double a, double b, double c, double size, double range) {
  ostringstream silent;
  streambuf *old = cout.rdbuf(silent.rdbuf());
  LinkedCell cells(mol, a, b, c, size, range);
  cout.rdbuf(old);
  return cells;
}

// energy computed directly from the definition of the potentials
static double referenceEnergy(const MoleculeTarget &mol, const GasBuffer &gas, const Interactions &in, const Vec3 &r,
                              const Vec3 &bond) {
  const auto lj = [&](const Vec3 &s, const vector<double> &c6, const vector<double> &c12) {
    double U = 0.0;
    for (int i = 0; i < mol.natoms; i++) {
      const double d = norm(s - Vec3(mol.x[i], mol.y[i], mol.z[i]));
      if (in.shortCutoff && d >= in.ljCutoff) continue;
      U += c12[i] / pow(d, 12) - c6[i] / pow(d, 6);
      if (in.shortCutoff) U -= c12[i] / pow(in.ljCutoff, 12) - c6[i] / pow(in.ljCutoff, 6);
    }
    return U;
  };
  const auto phi = [&](const Vec3 &s, Vec3 &E) {
    double sum = 0.0;
    const double rc = in.coulCutoff;
    for (int i = 0; i < mol.natoms; i++) {
      const Vec3 v = s - Vec3(mol.x[i], mol.y[i], mol.z[i]);
      const double d = norm(v);
      if (in.longCutoff && d >= rc) continue;
      sum += mol.q[i] * (in.longCutoff ? 1.0 / d - 1.5 / rc + 0.5 * d * d / pow(rc, 3) : 1.0 / d);
      E += (mol.q[i] * (1.0 / pow(d, 3) - (in.longCutoff ? 1.0 / pow(rc, 3) : 0.0))) * v;
    }
    return KCOUL * sum;
  };
  Vec3 E, unused;
  double U = 0.0;
  const double phi0 = phi(r, E);
  if (in.induced) U -= 0.5 * in.alpha * dot(E, E);
  if (!gas.linear) return U + lj(r, mol.lj1, mol.lj2);
  if (gas.centralLJ) U += lj(r, mol.lj1_central, mol.lj2_central);
  if (in.coulomb) U += gas.centralCharge * phi0;
  for (double side : {0.5, -0.5}) {
    const Vec3 s = r + side * bond;
    U += lj(s, mol.lj1, mol.lj2);
    if (in.coulomb) U += gas.outerCharge * phi(s, unused);
  }
  return U;
}

static void testForces(const string &root) {
  for (unsigned int flag = 1; flag <= 5; flag++) {
    const GasBuffer gas(flag);
    for (int option = 0; option < 16; option++) {
      Interactions in;
      in.coulomb = gas.linear && (option & 1);
      in.induced = option & 2;
      in.shortCutoff = option & 4;
      in.longCutoff = option & 8;
      in.ljCutoff = 12.0;
      in.coulCutoff = 25.0;
      in.alpha = 1.7 * KCOUL;
      if (!gas.linear && (option & 1)) continue;

      MoleculeTarget mol = load(root + "/inputs/molecules/04_1ubq_charge_4e_min.xyz", flag);
      const double L = 50.0;
      const LinkedCell cells = makeCells(mol, L, L, L, 12.01, in.finite() ? in.range() : 0.0);
      const Force force(mol, cells, gas, in);

      double energyError = 0.0, forceError = 0.0;
      RandomNumber random(1234, option);
      const auto uniform = [&](double s) { return s * (2.0 * random.getRandomNumber() - 1.0); };
      for (int n = 0; n < 40;) {
        // some positions are out of the box, that has no neighbor list there
        const Vec3 r(uniform(55.0), uniform(55.0), uniform(55.0));
        Vec3 bond(uniform(1.0), uniform(1.0), uniform(1.0));
        bond = (2.0 * gas.halfLength / norm(bond)) * bond;
        double closest = 1.0e9;
        for (int i = 0; i < mol.natoms; i++)
          closest = min(closest, norm(r - Vec3(mol.x[i], mol.y[i], mol.z[i])));
        if (closest < 3.5) continue;
        n++;

        Vec3 f, fbond;
        const double U = force.compute(r, bond, f, fbond);
        const double ref = referenceEnergy(mol, gas, in, r, bond);
        energyError = max(energyError, abs(U - ref) / (abs(ref) + 1.0e-3));

        // central differences of the reference energy; fbond/2 is -dU/d(bond)
        const double h = 1.0e-4;
        const Vec3 axes[3] = {{h, 0, 0}, {0, h, 0}, {0, 0, h}};
        for (const Vec3 &e : axes) {
          const auto slope = [&](double right, double left) { return -(right - left) / (2.0 * h); };
          const double fr = slope(referenceEnergy(mol, gas, in, r + e, bond), referenceEnergy(mol, gas, in, r - e, bond));
          forceError = max(forceError, abs(dot(f, e) / h - fr) / (norm(f) + 1.0e-2));
          if (!gas.linear) continue;
          const double fb = slope(referenceEnergy(mol, gas, in, r, bond + e), referenceEnergy(mol, gas, in, r, bond - e));
          forceError = max(forceError, abs(0.5 * dot(fbond, e) / h - fb) / (norm(fbond) + 1.0e-2));
        }
      }
      char name[200];
      snprintf(name, sizeof(name), "forces %-3s coulomb %d induced %d cutoffs %d/%d: energy error %.1e, force error %.1e",
               gas.gas_type.c_str(), in.coulomb, in.induced, in.shortCutoff, in.longCutoff, energyError, forceError);
      check(energyError < 1.0e-8 && forceError < 2.0e-3, name);
    }
  }
}

// with cutoffs the forces must be zero on the whole surface where the trajectories start
static void testEllipsoid(const string &root) {
  const GasBuffer gas(2);
  for (int shape = 0; shape < 2; shape++) {
    MoleculeTarget mol = shape == 0 ? rod(2) : load(root + "/inputs/molecules/04_1ubq_charge_4e_min.xyz", 2);
    Interactions in;
    in.coulomb = in.induced = true;
    in.ljCutoff = 12.0;
    in.coulCutoff = 25.0;
    in.alpha = 1.7 * KCOUL;
    const double radius = in.range() + gas.halfLength;
    double a = mol.maxX + radius, b = mol.maxY + radius, c = mol.maxZ + radius;
    enclosingEllipsoid(mol, radius, a, b, c);
    const LinkedCell cells = makeCells(mol, a, b, c, 12.01, in.range());
    const Force force(mol, cells, gas, in);

    double largest = 0.0, closest = 1.0e9;
    RandomNumber random(99, shape);
    for (int n = 0; n < 20000; n++) {
      const double cosT = 2.0 * random.getRandomNumber() - 1.0, phi = 2.0 * M_PI * random.getRandomNumber();
      const double sinT = sqrt(1.0 - cosT * cosT);
      const Vec3 r(a * sinT * cos(phi), b * sinT * sin(phi), c * cosT);
      const Vec3 bond(0.0, 0.0, 2.0 * gas.halfLength);
      Vec3 f, fbond;
      largest = max(largest, abs(force.compute(r, bond, f, fbond)) + norm(f));
      for (int i = 0; i < mol.natoms; i++)
        closest = min(closest, norm(r - Vec3(mol.x[i], mol.y[i], mol.z[i])));
    }
    char name[200];
    snprintf(name, sizeof(name), "ellipsoid %s: no force on the surface, closest atom at %.3f Ang (radius %.3f)",
             shape == 0 ? "elongated" : "compact", closest, radius);
    check(largest == 0.0 && closest >= radius - 1.0e-6 && closest < radius + 1.0, name);
  }
}

// the orientation is a rotation to the principal axes, also for symmetric molecules
static void testOrientation() {
  const struct {
    const char *name, *atoms;
    int natoms;
  } cases[] = {
      {"single atom", "C 1 2 3 1\n", 1},
      {"linear along x", "C 0 0 0 0\nC 1.3 0 0 0\nO 2.6 0 0 0\n", 3},
      {"linear along y", "C 0 0 0 0\nC 0 1.3 0 0\nO 0 2.6 0 0\n", 3},
      {"linear diagonal", "C 0 0 0 0\nC 1 1 1 0\nO 2 2 2 0\n", 3},
      {"planar", "C 0 0 0 0\nC 1.4 0 0 0\nN 2.1 1.2 0 0\nO 0.3 2.4 0 0\n", 4},
      {"asymmetric", "C 0 0 0 0\nC 1.4 0.1 0 0\nN 2.1 1.2 0.7 0\nO 0.3 2.4 -1.5 0\n", 4},
  };
  for (const auto &test : cases) {
    const MoleculeTarget mol = fromText(test.atoms, test.natoms, 1);
    istringstream stream(test.atoms);
    vector<Vec3> old(test.natoms), now(test.natoms);
    string symbol;
    double q;
    for (int i = 0; i < test.natoms; i++) {
      stream >> symbol >> old[i].x >> old[i].y >> old[i].z >> q;
      now[i] = Vec3(mol.x[i], mol.y[i], mol.z[i]);
    }
    double error = 0.0, products = 0.0;
    for (int i = 0; i < test.natoms; i++)
      for (int j = 0; j < i; j++) error = max(error, abs(norm(old[i] - old[j]) - norm(now[i] - now[j])));
    if (test.natoms > 3) // the handedness is preserved
      error = max(error, abs(dot(cross(old[1] - old[0], old[2] - old[0]), old[3] - old[0]) -
                             dot(cross(now[1] - now[0], now[2] - now[0]), now[3] - now[0])));
    double xy = 0.0, xz = 0.0, yz = 0.0;
    for (int i = 0; i < test.natoms; i++) {
      xy += mol.m[i] * mol.x[i] * mol.y[i];
      xz += mol.m[i] * mol.x[i] * mol.z[i];
      yz += mol.m[i] * mol.y[i] * mol.z[i];
    }
    products = max(abs(xy), max(abs(xz), abs(yz)));
    check(error < 1.0e-9 && products < 1.0e-9 && mol.maxZ >= mol.maxX && mol.maxZ >= mol.maxY,
          string("orientation ") + test.name);
  }
}

static void testRandom() {
  // known answers of Random123 and of the C++26 standard (10000th value of std::philox4x32)
  const RandomNumber::Block zero = RandomNumber::philox({0, 0, 0, 0}, 0, 0);
  check(zero == RandomNumber::Block{0x6627e8d5u, 0xe169c58du, 0xbc57ac4cu, 0x9b00dbd8u}, "philox zero counter");
  check(RandomNumber::philox({2499, 0, 0, 0}, 20111115u, 0)[3] == 1955073260u, "philox 10000th value");

  double sum = 0.0, sum2 = 0.0, largest = 0.0;
  const int n = 200000;
  for (int j = 0; j < n; j++) {
    RandomNumber random(7, (1ull << 32) + j);
    for (int k = 0; k < 5; k++) {
      const double u = random.getRandomNumber();
      sum += u / (5.0 * n);
      sum2 += u * u / (5.0 * n);
      largest = max(largest, u);
    }
  }
  check(abs(sum - 0.5) < 1.5e-3 && abs(sum2 - 1.0 / 3.0) < 1.5e-3 && largest < 1.0, "philox uniform in [0,1)");
}

int main(int argc, char **argv) {
  const string root = argc > 1 ? argv[1] : ".";
  testRandom();
  testOrientation();
  testEllipsoid(root);
  testForces(root);
  fprintf(stderr, "%d failures\n", failures);
  return failures == 0 ? 0 : 1;
}
