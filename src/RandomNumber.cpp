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

#include "headers/RandomNumber.h"

// counter: {block of the trajectory, 0, trajectory index (64 bits)}, so that two trajectories
// never use the same numbers
RandomNumber::RandomNumber(std::uint32_t seed, std::uint64_t trajectory)
    : seed(seed),
      counter{0, 0, static_cast<std::uint32_t>(trajectory), static_cast<std::uint32_t>(trajectory >> 32)} {}

// 10 rounds, with the multipliers and key increments of the reference algorithm
RandomNumber::Block RandomNumber::philox(Block c, std::uint32_t key0, std::uint32_t key1) {
  for (int round = 0; round < 10; round++) {
    const std::uint64_t p0 = std::uint64_t(0xD2511F53u) * c[0];
    const std::uint64_t p1 = std::uint64_t(0xCD9E8D57u) * c[2];
    c = {static_cast<std::uint32_t>(p1 >> 32) ^ c[1] ^ key0, static_cast<std::uint32_t>(p1),
         static_cast<std::uint32_t>(p0 >> 32) ^ c[3] ^ key1, static_cast<std::uint32_t>(p0)};
    key0 += 0x9E3779B9u;
    key1 += 0xBB67AE85u;
  }
  return c;
}

double RandomNumber::getRandomNumber() {
  // each block has four numbers
  if (used == 4) {
    values = philox(counter, seed, 0);
    counter[0]++;
    used = 0;
  }
  return values[used++] / 4294967296.0;
}
