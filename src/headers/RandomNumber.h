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

#ifndef MASSCCS_V1_RANDOMNUMBER_H
#define MASSCCS_V1_RANDOMNUMBER_H

#include <array>
#include <cstdint>

/*
 * Philox4x32-10 counter based generator (Salmon et al., SC11), the same algorithm as
 * std::philox4x32 of C++26. The numbers are a function of the seed and of the trajectory
 * index only, so they do not depend on the number of threads and need not be stored.
 */
class RandomNumber {
public:
  using Block = std::array<std::uint32_t, 4>;

  RandomNumber(std::uint32_t seed, std::uint64_t trajectory);

  // uniform in [0,1): never returns 1
  double getRandomNumber();

  static Block philox(Block counter, std::uint32_t key0, std::uint32_t key1);

private:
  std::uint32_t seed;
  Block counter;
  Block values{};
  int used = 4;
};

#endif // MASSCCS_V1_RANDOMNUMBER_H
