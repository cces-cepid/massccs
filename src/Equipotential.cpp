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

#include "headers/Equipotential.h"
#include "headers/Constants.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace std;

Equipotential::Equipotential(const MoleculeTarget &moleculeTarget, const GasBuffer &gas,
                             const Interactions &interactions, double temperature, double mu)
    : mol(moleculeTarget), gas(gas), inter(interactions) {
  const double v_mb = 2.0*sqrt((2.0 * BOLTZMANN_K * temperature)/(M_PI * mu * AMU_TO_KG)); // v(m/s)
  const double v2_mb = 3.0 * BOLTZMANN_K * temperature/(mu * AMU_TO_KG);
  const double sig_mb = sqrt(v2_mb - v_mb*v_mb);
  const double v_min_mb = v_mb - 2.0*sig_mb;
  Ek_min = 0.01 * 0.5 * mu * AMU_TO_KG * pow(v_min_mb,2.0) * J_TO_eV * eV_TO_KCAL_MOL;

  equipotentialpoints();
  ellipsoid();
  print();
}

/* this routine is adapted from the CoSIMS software
 * for more information review the following github project
 * https://github.com/ChristopherAMyers/CoSIMS
 */  

void Equipotential::equipotentialpoints() {
/*
This functions generates the potential energy boundry
that will be fit to an ellipsoid. Any particle outside this
boundry (and thus the ellipsoid) is defined to have a
potential energy deemed to be zero (by approximation).
The zero potential energy is chosen such that the kinetic
energy of the slowest possible moving gas particle is only
lowered by 1%. The boundry thus defines the starting and
ending position of all gas particle trajectories.
*/

const int numRotations = 20;                         //number of rotations about z-axis
const double velMag = 0.1;                           //incrimental vector
const double maxX = mol.maxX, maxY = mol.maxY, maxZ = mol.maxZ;
double posMag = max(maxX, maxY);                     //starting distance from z-axis

//first, find maximum extent along z-axis, from an initial position equal maxZ + 20 Angstrom
Vec3 pos(0.0, 0.0, maxZ + 20.0);
//total energy is negative: increment instead of decrement 0.5 Angstrom
const double slope = potential(pos) + Ek_min < 0.0 ? -1.0 : 1.0;
double zMax = 0.0;                                   //maximum extent along z-axis
while (true) {
  const double previous = pos.z;
  pos.z -= 0.5*slope;
  //found closest distance along z-axis
  if ((potential(pos) + Ek_min)*slope < 0.0) {
    zMax = max(pos.z, previous);
    break;
  }
  if (pos.z < 0.0 || pos.z > 1.0e5)
    throw runtime_error("the equipotential surface was not found: use \"Equipotential\": \"no\"");
}

//start search from bottom-up
zMax *= 1.3;
posMag += abs(zMax - maxZ);
const int maxZLevels = max(25, (int)ceil(zMax));
const double zInc = 2*zMax/maxZLevels;

const int numPoints = (maxZLevels + 1)*numRotations;
vector<Vec3> points(numPoints);
vector<char> found(numPoints, 0);

//each point is searched independently of the others
#pragma omp parallel for schedule(dynamic)
for (int p = 0; p < numPoints; p++) {
  const double theta = (p % numRotations)*2.0*M_PI/numRotations;
  const Vec3 start(posMag*cos(theta), posMag*sin(theta), -zMax + (p / numRotations)*zInc);

  //if within the boundry that is being set up, search from inside-out instead
  const double slope = potential(start) + Ek_min < 0.0 ? -1.0 : 1.0;
  const Vec3 vel(-velMag*slope*cos(theta), -velMag*slope*sin(theta), 0.0);

  Vec3 pos = start, prevPos = start;
  while (true) {
    //potential energy vs kinetic energy condition
    if ((potential(pos) + Ek_min)*slope < 0.0) {
      //choose point with farthest distance
      points[p] = norm(prevPos) > norm(pos) ? prevPos : pos;
      found[p] = 1;
      break;
    }
    //energy condition was not met, but traversed across other side of molecule
    if (start.x*pos.x + start.y*pos.y <= 0.0) break;
    prevPos = pos;
    pos += vel;
  }
}

for (int p = 0; p < numPoints; p++)
  if (found[p]) boundryPoints.push_back(points[p]);
if (boundryPoints.size() < 4)
  throw runtime_error("the equipotential surface was not found: use \"Equipotential\": \"no\"");
}

/*
 * Potential of the gas at the position. For the linear gases it is the average, with
 * Boltzmann weights at 500 K, of the molecule oriented along X, Y and Z. The cutoffs are not
 * applied: the surface is defined by the value of the potential.
 */
double Equipotential::potential(const Vec3 &pos) const {
  const int natoms = mol.natoms;
  const double *x = mol.x.data(), *y = mol.y.data(), *z = mol.z.data(), *q = mol.q.data();

  // center of the gas: field, coulomb and, except in N2, Lennard-Jones
  const bool lj = !gas.linear || gas.centralLJ;
  const double *lj1 = gas.linear ? mol.lj1_central.data() : mol.lj1.data();
  const double *lj2 = gas.linear ? mol.lj2_central.data() : mol.lj2.data();
  double Ulj = 0.0, phi = 0.0, Ex = 0.0, Ey = 0.0, Ez = 0.0;
  #pragma omp simd reduction(+:Ulj,phi,Ex,Ey,Ez)
  for (int i = 0; i < natoms; i++) {
    const double dx = pos.x - x[i], dy = pos.y - y[i], dz = pos.z - z[i];
    const double r2inv = 1.0/(dx*dx + dy*dy + dz*dz);
    const double r6inv = r2inv*r2inv*r2inv;
    const double qrinv = q[i]*sqrt(r2inv);
    Ulj += r6inv*(lj2[i]*r6inv - lj1[i]);
    phi += qrinv;
    Ex += qrinv*r2inv*dx;
    Ey += qrinv*r2inv*dy;
    Ez += qrinv*r2inv*dz;
  }
  double center = lj ? Ulj : 0.0;
  if (inter.induced) center -= 0.5*inter.alpha*(Ex*Ex + Ey*Ey + Ez*Ez);
  if (!gas.linear) return center;
  if (inter.coulomb) center += gas.centralCharge*KCOUL*phi;

  const double d = gas.halfLength;
  const Vec3 axis[3] = {{d, 0.0, 0.0}, {0.0, d, 0.0}, {0.0, 0.0, d}};
  double Umol[3];
  for (int k = 0; k < 3; k++) {
    Umol[k] = center;
    for (const Vec3 &site : {pos + axis[k], pos - axis[k]}) {
      double Usite = 0.0, phiSite = 0.0;
      #pragma omp simd reduction(+:Usite,phiSite)
      for (int i = 0; i < natoms; i++) {
        const double dx = site.x - x[i], dy = site.y - y[i], dz = site.z - z[i];
        const double r2inv = 1.0/(dx*dx + dy*dy + dz*dz);
        const double r6inv = r2inv*r2inv*r2inv;
        Usite += r6inv*(mol.lj2[i]*r6inv - mol.lj1[i]);
        phiSite += q[i]*sqrt(r2inv);
      }
      Umol[k] += Usite;
      if (inter.coulomb) Umol[k] += gas.outerCharge*KCOUL*phiSite;
    }
  }

  const double Umin = min(Umol[0],min(Umol[1],Umol[2]));
  const double kBT = BOLTZMANN_K * 500.0 * J_TO_eV * eV_TO_KCAL_MOL;
  double Z = 0.0, pot = 0.0;
  for (double U : Umol) {
    const double weight = exp(-(U - Umin)/kBT);
    Z += weight;
    pot += weight*U;
  }
  return pot/Z;
}

void Equipotential::ellipsoid() {
//stores summation information
double mu = 0, nu = 0, epsilon = 0, delta = 0, sigma = 0, rho = 0;
double alpha = 0, beta = 0, gamma = 0;
double A = 0, B = 0, C = 0;
rmsd = 0;

//variables for ellipsoid surface area
double p, f, deriv_a, deriv_b, deriv_c;

//stores uncertainty information
aUncert = 0, bUncert = 0, cUncert = 0;

//double x2 = 0, y2 = 0, z2 = 0, x4 = 0, y4 = 0, z4 = 0, x2y2 = 0, x2z2 = 0, y2z2 = 0;

//calculate sumamtion over data coordinates
for (size_t i = 0; i < boundryPoints.size(); i++) {
  double x2 = boundryPoints[i].x*boundryPoints[i].x;
  double y2 = boundryPoints[i].y*boundryPoints[i].y;
  double z2 = boundryPoints[i].z*boundryPoints[i].z;

  double x4 = x2*x2;
  double y4 = y2*y2; 
  double z4 = z2*z2;

  mu = mu + x4;
  nu = nu + y4;
  epsilon = epsilon + z4;

  delta = delta + x2*y2;
  sigma = sigma + x2*z2;
  rho = rho + y2*z2;

  alpha = alpha + x2;
  beta = beta + y2;
  gamma = gamma + z2;
}

double det = epsilon*mu*nu - epsilon*delta*delta - mu*rho*rho + 2 * delta*rho*sigma - nu*sigma*sigma;

A = (alpha*(nu*epsilon - rho*rho)
   + delta*(rho*gamma - beta*epsilon)
   + sigma*(beta*rho - nu*gamma)) / det;

B = (mu*(beta*epsilon - gamma*rho)
   + alpha*(rho*sigma - delta*epsilon)
   + sigma*(delta*gamma - beta*sigma)) / det;

C = (mu*(nu*gamma - beta*rho)
   + delta*(beta*sigma - delta*gamma)
   + alpha*(delta*rho - nu*sigma)) / det;

if (!(A > 0.0 && B > 0.0 && C > 0.0))
  throw runtime_error("the ellipsoid fit failed: use \"Equipotential\": \"no\"");

a = 1.0/sqrt(A); b = 1.0/sqrt(B); c = 1.0/sqrt(C);

rmsd = sqrt((A*A*mu + B*B*nu + C*C*epsilon +
     2 * (A*B*delta + B*C*rho + A*C*sigma - A*alpha - B*beta - C*gamma) + boundryPoints.size()) / (boundryPoints.size() - 1));
cov_aa = 2 * rmsd*rmsd* (epsilon*nu - rho*rho)*a*a     / (4 * A*A * det);
cov_bb = 2 * rmsd*rmsd* (epsilon*mu - sigma*sigma)*b*b / (4 * B*B * det);
cov_cc = 2 * rmsd*rmsd* (mu*nu - delta*delta)*c*c      / (4 * C*C * det);

cov_ab = 2 * rmsd*rmsd* (rho*sigma - delta*epsilon)*a*b / (4 * A*B * det);
cov_ac = 2 * rmsd*rmsd* (delta*rho - nu*sigma)*a*c      / (4 * A*C * det);
cov_bc = 2 * rmsd*rmsd* (delta*sigma - mu*rho)*b*c      / (4 * B*C * det);

aUncert = (a / A)*sqrt((epsilon*nu - rho*rho) * 2 / det)*rmsd/2;
bUncert = (b / B)*sqrt((epsilon*mu - sigma*sigma) * 2 / det)*rmsd/2;
cUncert = (c / C)*sqrt((mu*nu - delta*delta) * 2 / det)*rmsd/2;

avgAxes = (a + b + c) / 3.0;
avgAxesUncert = sqrt(cov_aa + cov_bb + cov_cc + 2 * (cov_ab + cov_ac + cov_bc)) / 3.0;

// aproximate formule of area
p = 1.6075;
f = (pow(a*b, p) + pow(a*c, p) + pow(b*c, p)) / 3;
surfArea = 4 * M_PI*pow(f, 1.0/p);
deriv_a = surfArea*pow(a, p - 1)*(pow(b, p) + pow(c, p)) / (3 * f);
deriv_b = surfArea*pow(b, p - 1)*(pow(a, p) + pow(c, p)) / (3 * f);
deriv_c = surfArea*pow(c, p - 1)*(pow(a, p) + pow(b, p)) / (3 * f);

surfAreaUncert = sqrt(deriv_a*deriv_a*cov_aa + deriv_b*deriv_b*cov_bb + deriv_c*deriv_c*cov_cc
      + 2 * (deriv_a*deriv_b*cov_ab + deriv_a*deriv_c*cov_ac + deriv_b*deriv_c*cov_bc));
}

void Equipotential::print() {

cout << "*********************************************************"
            << endl;
cout << "Equipotential Ellipsoid: " << endl;
cout << "*********************************************************"
            << endl;
cout << "Axis Length: " << a << "  "<< b << "  "<< c << "  Ang" << endl;
cout << "Uncertainy: " << aUncert << "  "<< bUncert << "  "<< cUncert << endl;
cout << "Percent Uncert: " << aUncert*100/a << "  "<< bUncert*100/b << "  "<< cUncert*100/c << endl;
cout << "RMSD: " << rmsd << endl;
cout << "Covariance matrix: " << endl;
cout << "{  " << cov_aa << "  " << cov_ab << "  " << cov_ac << "  }" << endl;
cout << "{  " << cov_ab << "  " << cov_bb << "  " << cov_bc << "  }" << endl;
cout << "{  " << cov_ac << "  " << cov_bc << "  " << cov_cc << "  }" << endl;
cout << "Average ellipsoid axes: " << avgAxes << " +/- "<< avgAxesUncert << " Ang" << endl;
cout << "Ellipsoid surface area: " << surfArea << " +/- "<< surfAreaUncert << " Ang^2" << endl;

enlargeEllipsoidBoundry();

cout << "Ellipsoid axes further expanded by: " << enlargeAmount << " Ang" << endl;

}

void Equipotential::enlargeEllipsoidBoundry() {

double aOld = a;

bool accept = false;
double aInc = 0.01;
double bInc = 0.01;
double cInc = 0.01;
int i = 0;

double mag = 0;

// continue to enlarge ellipsoid until all
//boundry points are inside
do {
  //loop through all boundry points
  for (i = 0; i < (signed)boundryPoints.size() + 1; i++) {
     //incase running in an infinite loop
     if (i == (signed)boundryPoints.size() || a > 3*aOld) {
       accept = true;
       break;
     }

     //definition of al ellipsoid: (x/z)^2 + (y/b)^2 + (z/c)^2 = 1
     mag = boundryPoints[i].x*boundryPoints[i].x / (a*a)
         + boundryPoints[i].y*boundryPoints[i].y / (b*b)
         + boundryPoints[i].z*boundryPoints[i].z / (c*c);
     if (mag > 1) {
       a = a + aInc;
       b = b + bInc;
       c = c + cInc;
       break;
     }
  }
} while (!accept);

enlargeAmount = a - aOld;

}
