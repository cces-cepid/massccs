# Results

MassCCS prints the results on the screen. To keep them, redirect the output to this directory:

```bash
./build/massccs inputs/configs/N2.json > results/c60_N2.log
```

The directory [`reference`](reference) has the outputs of the current version, to compare with new calculations:

| File | Molecule | Buffer gas |
|---|---|---|
| `ccs_He.log` | C60 | He |
| `ccs_Ar.log` | C60 | Ar |
| `ccs_N2.log` | C60 | N2 |
| `ccs_CO2.log` | C60 | CO2 |
| `ccs.out` | Ubiquitin (1UBQ) | He |

The input files were later moved to `inputs/`, so these outputs show the file names without the directory.

The published data set is in [`data`](../data).
