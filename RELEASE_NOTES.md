# Release notes

## 2.0.0

Changes since version 1.0.0 (March 2024).

### Read this first

**CCS values of small ions change.** The previous version discarded valid trajectories with strong deflections, mostly in N2 and CO2, so the CCS of small ions was too low. Recalculate the results of small ions obtained in N2, CO2 or Ar.

| Case | Previous CCS (Å²) | New CCS (Å²) | Lost trajectories, before → now |
|---|---|---|---|
| C60 / N2 | 181.3 ± 4.3 | 211.9 ± 2.5 | 264 → 0 |
| C60 / CO2 | 206.5 ± 4.7 | 281.3 ± 3.0 | 494 → 0 |
| C60 / He | 132.0 ± 3.8 | 123.5 ± 1.9 | 10 → 0 |
| Ubiquitin / N2 | 1277 ± 53 | 1265 ± 33 | 0 → 0 |
| Ubiquitin / He | 972 ± 47 | 1017 ± 31 | 0 → 0 |

C60 with 100 000 trajectories and ubiquitin with 10 000. As a reference, HPCCS gives 213.5 ± 3.8 Å² for C60 in N2 with the same Lennard-Jones parameters. The differences in He and in ubiquitin are within the statistical error.

The outputs in `data/outputs` were calculated with earlier versions and were not updated.

### What to change when you upgrade

- **File locations.** The examples moved out of the root directory: molecules to `inputs/molecules`, force fields to `inputs/force_fields` and JSON files to `inputs/configs`. Update the paths in your own JSON files if they used the old locations. Paths are still relative to the directory where the program is executed:

  ```bash
  ./build/massccs inputs/configs/input.json > results/c60_CO2.log
  ```

- **Same seed, different value.** The random number generator is new, so a given seed does not reproduce the values of earlier versions.
- **Invalid input is now an error.** The program stops with an `ERROR:` message and exit code 1 for missing files, invalid numbers, invalid options and atoms without force field parameters. XYZ files need 4 or 5 columns in every line and the exact number of atoms.
- **Scripts that read the output.** Only the first 100 iterations are printed one by one. The average and the error always use all of them.
- **Meaning of the error.** `error value of CCS` is now the standard error calculated from all the trajectories, instead of from the iterations. It is also valid with `nIter` = 1.

### Corrected results

- Trajectories are no longer discarded by the angle they sweep. A trajectory is lost only if its energy is not conserved, after up to 4 repetitions with a smaller time step, or if it reaches one million steps. The program reports both counts and warns above 0.1 %.
- Every combination of cutoffs, long-range forces and polarizability is calculated as requested. Before, some of them were replaced by Lennard-Jones only without a warning; this included the default options in He, where the induced dipole was ignored. The line `Interactions applied` shows what is used.
- CO2 with coulomb interaction and without polarizability no longer gives `NaN`.
- Several force variables were used without initialization, for example in N2 with polarizability and no cutoff.
- N2 and CO2 use the reduced mass, as He already did. The effect was 0.7 % for C60 in N2.
- Molecules that are linear, planar or aligned with an axis are oriented correctly, and a target with a single atom no longer crashes.

### Input files

- **MFJ:** files can be read; before, the program always stopped. The scaling factor and the charges are applied. Only the first conformation is used, with a warning.
- **PQR:** chain identifiers can be letters. Elements such as Cl, Br, Fe, Zn and Mg are recognized, and ions such as Na and Ca when the residue has the same name. They still need parameters in the force field. `HETATM` records are ignored, now with a warning.

### Performance

- The same trajectories run 1.9 to 3.1 times faster (8 threads, C60 and ubiquitin in He and N2, compared with the previous code after correcting the lost trajectories).
- The cost to reach the same statistical error is 2.1 to 5 times lower, because fewer trajectories miss the molecule. With the same `numberProbe` the total time can be similar to before, or longer, but the error is smaller; you can reduce `numberProbe`.
- Memory does not grow with the number of trajectories: 12 MB with 10 000 and with 100 000 for C60 (before, 12 and 49 MB).
- Results are the same with any number of threads. More than 2.1 billion trajectories can be requested.

### Build and tests

- Requirements: a C++17 compiler (GCC 9.3 or later, tested up to GCC 16) and CMake 3.13 or later (tested up to 4.5).
- New automated tests, executed with `ctest`. They need Python 3.7 or later.
- New `make install`. The program can be built without OpenMP (`-DUSE_OPENMP=OFF`).
- By default the program is optimized for the CPU where it is compiled. Use `-DUSE_NATIVE=OFF` to run it on other machines.

### Known limitations

- The largest target tested with this version has 1 235 atoms. Check a known case before production runs with very large complexes.
- Clang was not tested.
- The sigma values of `inputs/force_fields/oplsaa.ff` look wrong (for example, 67.2 Å for Na). The file was not changed; check it before using it.
- `charmm.json` and `gromos.json` use the force field `mobcalHe.ff`, not the one in their names. They were not changed.
