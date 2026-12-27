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

#include "headers/GasBuffer.h"
#include <stdexcept>

GasBuffer::GasBuffer(unsigned int gas_buffer_flag) {
  switch (gas_buffer_flag) {
  case 1:
    gas_type = "He";
    mass = 4.0026;
    break;
  case 2:
    gas_type = "N2";
    linear = true;
    outerMass = 14.007;
    mass = 2.0 * outerMass;
    outerCharge = -0.4825;
    centralCharge = 0.965;
    halfLength = 0.5488;
    break;
  case 3:
    // force field parameters of Harris and Yung (1995)
    // site  epsilon (K)  epsilon (kcal/mol)  sigma (A)  q(e)
    //  C     28.129         0.055            2.757    0.6512
    //  O     80.507         0.159            3.033   -0.3256
    // bond distance C-O 1.149 A
    gas_type = "CO2";
    linear = true;
    centralLJ = true;
    outerMass = 15.999;
    mass = 2.0 * outerMass + 12.011;
    outerCharge = -0.3256;
    centralCharge = 0.6512;
    halfLength = 1.149;
    break;
  case 4:
    gas_type = "Ar";
    mass = 39.948;
    break;
  case 5:
    gas_type = "co2";
    mass = 44.0098;
    break;
  default:
    throw std::invalid_argument("unknown buffer gas");
  }
  inertia = 2.0 * outerMass * halfLength * halfLength;
}
