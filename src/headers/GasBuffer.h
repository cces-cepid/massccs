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

#ifndef MASSCCS_V1_GASBUFFER_H
#define MASSCCS_V1_GASBUFFER_H

#include <string>

/*
 * Constant properties of the buffer gas, shared by all the trajectories.
 *  - atomic gases (He, Ar, co2 of one site): one Lennard-Jones site at the center of mass
 *  - linear gases (N2, CO2): two equal outer sites at +-halfLength plus a central site
 */
class GasBuffer {
public:
  explicit GasBuffer(unsigned int gas_buffer_flag);

  std::string gas_type;
  bool linear = false;       // rigid linear molecule
  bool centralLJ = false;    // the central site has Lennard-Jones interaction
  double mass = 0.0;         // amu
  double outerMass = 0.0;    // amu, mass of each outer site
  double outerCharge = 0.0;  // e
  double centralCharge = 0.0;// e
  double halfLength = 0.0;   // Ang, distance from the center to the outer sites
  double inertia = 0.0;      // amu.Ang^2
};

#endif // MASSCCS_V1_GASBUFFER_H
