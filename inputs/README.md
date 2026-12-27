# Inputs

* [`molecules`](molecules): structures of the targets, in PQR, XYZ-like or MFJ format.
* [`force_fields`](force_fields): Lennard-Jones parameters, used with the option `force-field`.
* [`configs`](configs): parameters of the calculations, in JSON. `input.json` is a starting point for new calculations.

The paths inside the JSON files are relative to the directory where `massccs` is executed. The examples are written to run from the root of the repository:

```bash
./build/massccs inputs/configs/input.json
```
