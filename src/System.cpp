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

#include "headers/System.h"
#include "headers/Constants.h"
#include "headers/Equipotential.h"
#include "headers/Parallel.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <vector>

using namespace std;

System::System(const char *inputFilename) : input(inputFilename), gas(input.gas_buffer_flag) {
  const double start = omp_get_wtime();
  omp_set_num_threads(input.nthreads); // before any parallel region

  input.printReadInput();
  setInteractions();

  const double start_molecule = omp_get_wtime();
  moleculeTarget.reset(
      new MoleculeTarget(input.targetFilename, input.gas_buffer_flag, input.user_ff, input.user_ff_flag));
  cout << "orientation time of molecule target: " << (omp_get_wtime() - start_molecule) << " s" << endl;

  // the relative motion of the gas and the target uses the reduced mass, for every buffer gas
  mu = moleculeTarget->mass * gas.mass / (moleculeTarget->mass + gas.mass);
  cout << "target mass: " << moleculeTarget->mass << " amu" << endl;
  cout << "gas mass: " << gas.mass << " amu" << endl;
  cout << "reduce mass: " << mu << " amu" << endl;
  cout << "charge state: " << moleculeTarget->Q << " e" << endl;

  const double start_ellipsoid = omp_get_wtime();
  if (input.equipotential_flag == 1) {
    const Equipotential equipotential(*moleculeTarget, gas, interactions, input.temperatureTarget, mu);
    a = equipotential.a;
    b = equipotential.b;
    c = equipotential.c;
  } else {
    geometricEllipsoid();
  }
  cout << "Ellipsoid axis length: " << a << "  " << b << "  " << c << "  Ang" << endl;
  cout << "ellipsoid calculation time: " << (omp_get_wtime() - start_ellipsoid) << " s" << endl;

  bmax = max(max(a, b), c);
  cout << "maximal impact parameter: " << bmax << " Ang" << endl;

  const double start_linked_cell = omp_get_wtime();
  linkedcell.reset(new LinkedCell(*moleculeTarget, a, b, c, input.lj_cutoff + input.skin,
                                  interactions.finite() ? interactions.range() : 0.0));
  cout << "linked-cell calculation time: " << (omp_get_wtime() - start_linked_cell) << " s" << endl;

  force.reset(new Force(*moleculeTarget, *linkedcell, gas, interactions));
  calculateCCS();
  cout << "Total time: " << (omp_get_wtime() - start) << " s" << endl;
}

// interactions applied in the calculation; every combination of the options is supported
void System::setInteractions() {
  interactions.coulomb = gas.linear && input.long_range_flag == 1;
  interactions.induced = input.polarizability_flag == 1;
  interactions.shortCutoff = input.short_range_cutoff == 1;
  interactions.longCutoff = input.long_range_cutoff == 1;
  interactions.ljCutoff = input.lj_cutoff;
  interactions.coulCutoff = input.coul_cutoff;
  interactions.alpha = input.alpha * KCOUL;

  const auto cutoff = [](bool cut) { return cut ? " (with cutoff)" : " (without cutoff)"; };
  cout << "Interactions applied             : Lennard-Jones" << cutoff(interactions.shortCutoff);
  if (interactions.coulomb) cout << ", coulomb" << cutoff(interactions.longCutoff);
  if (interactions.induced) cout << ", induced dipole" << cutoff(interactions.longCutoff);
  cout << endl;
  if (!gas.linear && input.long_range_flag == 1)
    cout << "NOTE: the one site gas " << gas.gas_type << " has no charges, so there is no coulomb interaction" << endl;
}

/*
 * CCS as the average over the trajectories of (area of the impact parameters)*(1 - cos(chi)).
 * The trajectories that do not reach the ellipsoid count as zero; the lost ones are excluded, so
 * a large fraction of them biases the result. Nothing is stored for each trajectory.
 */
void System::calculateCCS() {
  const long long Niter = input.nIter;
  const long long Ntraj = input.nProbe;
  const double area = M_PI * bmax * bmax;

  cout << "*********************************************************" << endl;
  cout << "Trajectory calculations " << endl;
  cout << "*********************************************************" << endl;

  const double start_ccs = omp_get_wtime();

  struct Totals {
    double dOmega = 0.0, dOmega2 = 0.0;
    long long Nfree = 0, Nscatter = 0, Nenergy = 0, Nsteps = 0;
  };
  vector<Totals> iterations(Niter);

  // a single loop over all the iterations: the threads do not wait at the end of each one
  #pragma omp parallel
  {
    vector<Totals> local(Niter); // totals of this thread, added at the end
    #pragma omp for schedule(dynamic) nowait
    for (long long j = 0; j < Niter * Ntraj; j++) {
      RandomNumber random(input.seed, j); // depends on the index, not on the thread
      Totals &total = local[j / Ntraj];
      Probe probe;
      double cosChi = 1.0;
      switch (setup(random, probe) ? run(probe, cosChi) : Outcome::Free) {
      case Outcome::Free: total.Nfree++; break;
      case Outcome::LostEnergy: total.Nenergy++; break;
      case Outcome::LostSteps: total.Nsteps++; break;
      case Outcome::Scattered:
        const double value = area * (1.0 - cosChi);
        total.dOmega += value;
        total.dOmega2 += value * value;
        total.Nscatter++;
        break;
      }
    }
    #pragma omp critical
    for (int i = 0; i < Niter; i++) {
      iterations[i].dOmega += local[i].dOmega;
      iterations[i].dOmega2 += local[i].dOmega2;
      iterations[i].Nfree += local[i].Nfree;
      iterations[i].Nscatter += local[i].Nscatter;
      iterations[i].Nenergy += local[i].Nenergy;
      iterations[i].Nsteps += local[i].Nsteps;
    }
  }

  double Omega = 0.0, sum = 0.0, sum2 = 0.0;
  long long valid = 0, lostEnergy = 0, lostSteps = 0;
  for (long long i = 0; i < Niter; i++) {
    const Totals &total = iterations[i];
    const long long n = total.Nfree + total.Nscatter;
    if (n == 0) throw runtime_error("all the trajectories were lost: reduce the time step dt");
    if (i < MAX_PRINTED_ITER) {
      cout << "Ntraj: " << Ntraj << endl;
      cout << "Nfree: " << total.Nfree << endl;
      cout << "Nscatter: " << total.Nscatter << endl;
      cout << "Nlost: " << total.Nenergy + total.Nsteps << endl;
      cout << "omega: " << total.dOmega / n << endl;
    }

    Omega += total.dOmega / n;
    sum += total.dOmega;
    sum2 += total.dOmega2;
    valid += n;
    lostEnergy += total.Nenergy;
    lostSteps += total.Nsteps;
  }
  if (Niter > MAX_PRINTED_ITER)
    cout << "NOTE: only the first " << MAX_PRINTED_ITER << " of " << Niter
         << " iterations were printed; the results below use all of them" << endl;
  cout << "CCS time: " << (omp_get_wtime() - start_ccs) << " s" << endl;

  const long long lost = lostEnergy + lostSteps;
  const double lostPercent = 100.0 * lost / (valid + lost);
  cout << "lost trajectories: " << lost << " (" << lostPercent << " %), energy: " << lostEnergy
       << ", steps limit: " << lostSteps << endl;
  if (lostPercent > MAX_LOST_PERCENT)
    cout << "WARNING: more than " << MAX_LOST_PERCENT
         << " % of the trajectories were lost, the CCS can be biased: reduce the time step dt" << endl;

  // standard error of the mean from the variance of the trajectories: unlike the deviation of
  // the iterations, it is reliable with few iterations and also available with only one
  const double mean = sum / valid;
  const double error = valid > 1 ? sqrt(max(0.0, sum2 / valid - mean * mean) / (valid - 1)) : 0.0;
  cout << "*********************************************************" << endl;
  cout << "average value of CCS = " << Omega / Niter << " Ang^2" << endl;
  cout << "error value of CCS = " << error << " Ang^2" << endl;
}

/*
 * Initial position on the ellipsoid surface and velocity of the gas. Returns false when the
 * trajectory does not cross the ellipsoid.
 */
bool System::setup(RandomNumber &random, Probe &probe) const {
  const auto uniform = [&]() { return random.getRandomNumber(); };

  // impact parameter, uniform in the disk of radius bmax
  const double bi = bmax * sqrt(uniform());

  // rotation Rz(theta) Ry(phi) Rz(gamma) with a uniform direction of the velocity
  const double gamma = 2.0 * M_PI * uniform();
  const double phi = asin(2.0 * uniform() - 1.0) + 0.5 * M_PI;
  const double theta = 2.0 * M_PI * uniform();
  const auto rotate = [](const Vec3 &v, double phi, double theta) {
    const Vec3 w(v.x * cos(phi) + v.z * sin(phi), v.y, -v.x * sin(phi) + v.z * cos(phi));
    return Vec3(w.x * cos(theta) - w.y * sin(theta), w.x * sin(theta) + w.y * cos(theta), w.z);
  };

  // the flux weighted distribution v^5 exp(-m v^2/2kT) is a gamma distribution of order 3 for
  // m v^2/2kT, that is, the sum of three exponential variables
  // (1 - uniform is never zero, so the logarithm is finite)
  const double energy = -log((1.0 - uniform()) * (1.0 - uniform()) * (1.0 - uniform()));
  const double speed = sqrt(2.0 * BOLTZMANN_K * input.temperatureTarget * energy / (mu * AMU_TO_KG)) * FS_TO_S / ANG_TO_M;

  probe.r = rotate({bi * cos(gamma), bi * sin(gamma), bmax}, phi, theta);
  probe.v = rotate({0.0, 0.0, -speed}, phi, theta);

  // intersection with the ellipsoid
  const Vec3 ur(probe.r.x / a, probe.r.y / b, probe.r.z / c);
  const Vec3 uv(probe.v.x / a, probe.v.y / b, probe.v.z / c);
  const Vec3 normal = cross(ur, uv);
  const double uv2 = dot(uv, uv);
  const double delta = uv2 - dot(normal, normal);
  if (delta < 0.0 || uv2 == 0.0) return false;
  probe.r += ((-dot(ur, uv) - sqrt(delta)) / uv2) * probe.v;

  if (gas.linear) {
    const double thetaGas = asin(2.0 * uniform() - 1.0) + 0.5 * M_PI;
    const double phiGas = 2.0 * M_PI * uniform();
    const double psi = 2.0 * M_PI * uniform();
    // thermal angular velocity of a linear rotor, perpendicular to its axis
    const double omega = sqrt(-2.0 * BOLTZMANN_K * input.temperatureTarget / gas.inertia * log(1.0 - uniform())) *
                         OMEGA_TO_FS_INV;
    probe.bond = rotate({0.0, 0.0, 2.0 * gas.halfLength}, thetaGas, phiGas);
    probe.bondVelocity = cross(rotate({omega * cos(psi), omega * sin(psi), 0.0}, thetaGas, phiGas), probe.bond);
  }
  return true;
}

double System::kineticEnergy(const Probe &probe) const {
  // translation with the reduced mass and rotation: 1/2 (m/2) |d(bond)/dt|^2
  return 0.5 * amuAngfs2_to_KCAL_MOL *
         (mu * dot(probe.v, probe.v) + 0.5 * gas.outerMass * dot(probe.bondVelocity, probe.bondVelocity));
}

/*
 * Velocity Verlet trajectory of the gas, from the ellipsoid surface until it leaves it. The bond
 * of the linear gases is constrained (RATTLE). The center of mass only depends on the total force
 * and the bond only on the difference of the forces on the outer sites, because the central
 * site is always at the middle.
 *
 * The end of a trajectory only depends on the energy conservation and on the number of steps: the
 * angle swept around the target can not be limited, as it is almost pi without any interaction.
 * If the energy is not conserved the trajectory is repeated from the start with half of the time step.
 */
System::Outcome System::run(const Probe &initial, double &cosChi) const {
  const double tolerance = gas.linear ? 1.0 : 0.5; // energy conservation in %
  const double bond2 = 4.0 * gas.halfLength * gas.halfLength;
  Vec3 f0, fbond0;
  const double Ei = force->compute(initial.r, initial.bond, f0, fbond0) + kineticEnergy(initial);

  double dt = input.dt;
  for (int retry = 0; retry <= MAX_ENERGY_RETRIES; retry++, dt *= 0.5) {
    const double kick = 0.5 * dt / mu * KCALMOLANGAMU_TO_ANGFS2;
    const double kickBond = gas.linear ? 0.5 * dt / gas.outerMass * KCALMOLANGAMU_TO_ANGFS2 : 0.0;
    Probe p = initial;
    Vec3 f = f0, fbond = fbond0;
    double U = 0.0;
    bool outside = false;

    for (long step = 0; step < MAX_STEPS && !outside; step++) {
      // first half
      p.v += kick * f;
      p.r += dt * p.v;
      if (gas.linear) {
        const Vec3 old = p.bond;
        p.bondVelocity += kickBond * fbond;
        p.bond += dt * p.bondVelocity;
        const double old2 = dot(old, old), projection = dot(p.bond, old);
        const double det = projection * projection - old2 * (dot(p.bond, p.bond) - bond2);
        const double lambda = (projection - sqrt(max(det, 0.0))) / old2;
        p.bond += -lambda * old;
        p.bondVelocity += (-lambda / dt) * old;
      }

      U = force->compute(p.r, p.bond, f, fbond);

      // second half
      p.v += kick * f;
      if (gas.linear) {
        p.bondVelocity += kickBond * fbond;
        p.bondVelocity += (-dot(p.bond, p.bondVelocity) / dot(p.bond, p.bond)) * p.bond;
      }

      const Vec3 u(p.r.x / a, p.r.y / b, p.r.z / c);
      outside = dot(u, u) > 1.0;
    }
    if (!outside) return Outcome::LostSteps;

    const double E = U + kineticEnergy(p);
    cosChi = dot(initial.v, p.v) / (norm(initial.v) * norm(p.v));
    if (isFinite(E) && isFinite(cosChi) && abs(E - Ei) <= 0.01 * tolerance * abs(Ei)) {
      cosChi = min(1.0, max(-1.0, cosChi));
      return Outcome::Scattered;
    }
  }
  return Outcome::LostEnergy;
}

/*
 * True when the sphere is inside of the ellipsoid of semi-axes e: the center is inside and the
 * closest point of the surface is not closer than the radius. The closest point is
 * e_i^2 p_i/(t + e_i^2), with t the largest root of sum (e_i p_i/(t + e_i^2))^2 = 1 (Eberly).
 */
static bool sphereInside(const double (&center)[3], double radius, const double (&e)[3]) {
  const double emin = min(e[0], min(e[1], e[2]));
  double p[3], gap[3], inside = 0.0;
  for (int i = 0; i < 3; i++) {
    p[i] = max(abs(center[i]), 1.0e-9); // the root is not singular out of the symmetry planes
    gap[i] = e[i] * e[i] - emin * emin;
    inside += p[i] * p[i] / (e[i] * e[i]);
  }
  if (inside >= 1.0) return false;

  double lo = 0.0, hi = emin * emin; // s = t + emin^2
  for (int iteration = 0; iteration < 100; iteration++) {
    const double s = 0.5 * (lo + hi);
    double g = -1.0;
    for (int i = 0; i < 3; i++) {
      const double term = e[i] * p[i] / (s + gap[i]);
      g += term * term;
    }
    (g > 0.0 ? lo : hi) = s;
    if (hi - lo <= 1.0e-13 * hi) break;
  }
  double distance2 = 0.0;
  for (int i = 0; i < 3; i++) {
    const double d = e[i] * e[i] * p[i] / (hi + gap[i]) - p[i];
    distance2 += d * d;
  }
  return distance2 >= radius * radius;
}

void enclosingEllipsoid(const MoleculeTarget &mol, double radius, double &a, double &b, double &c) {
  double grow = 0.0;
  for (int i = 0; i < mol.natoms; i++) {
    const double center[3] = {mol.x[i], mol.y[i], mol.z[i]};
    const auto inside = [&](double extra) {
      const double e[3] = {a + extra, b + extra, c + extra};
      return sphereInside(center, radius, e);
    };
    if (inside(grow)) continue;
    double lo = grow, step = 0.01;
    while (!inside(grow + step)) step *= 2.0;
    double hi = grow + step;
    while (hi - lo > 1.0e-3) {
      const double middle = 0.5 * (lo + hi);
      (inside(middle) ? hi : lo) = middle;
    }
    grow = hi;
  }
  a += grow;
  b += grow;
  c += grow;
}

void System::geometricEllipsoid() {
  // Starting farther than needed only adds trajectories that miss the target and increases the error.
  // With cutoffs the forces are exactly zero when all the gas sites are beyond them, so the
  // trajectories start there. Without them the interaction never vanishes and the
  // trajectories start at twice the cutoff value.
  const double radius = (interactions.finite() ? 1.0 : 2.0) * interactions.range() + gas.halfLength + input.skin;

  cout << "*********************************************************" << endl;
  cout << "Geometric Ellipsoid: " << endl;
  cout << "*********************************************************" << endl;
  cout << "maximal distances: " << moleculeTarget->maxX << "  " << moleculeTarget->maxY << "  " << moleculeTarget->maxZ
       << "  Ang" << endl;

  a = moleculeTarget->maxX + radius;
  b = moleculeTarget->maxY + radius;
  c = moleculeTarget->maxZ + radius;
  cout << "Initial axis length: " << a << "  " << b << "  " << c << "  Ang" << endl;
  enclosingEllipsoid(*moleculeTarget, radius, a, b, c);
}
