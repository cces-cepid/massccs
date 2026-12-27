Complete Parameters description 
===============================

Each possible program option that can be used in the parameter input file is listed below along with a brief description of its functionality. It is worth mentioning that not all CHAPTER options need to be included in the parameter input file. The user can choose which ones (if any) are appropriate for their simulation. In this way, all options, including the parameter input file itself, are optional. As a result, each changeable variable also has a default value.

numberProbe-tag
---------------
Number of trajectories calculations per CCS integral.

Default value: 10000

nIter-tag
---------
Number of CCS integrals. Only the first 100 are printed one by one; the average and the error use all of them.

Default value: 10

nthreads-tag
------------
Number of threads allocated for execution.

Default value: maximal available threads

Temp-tag
--------
Temperature, in Kelvin, of the buffer gas.

Default value: 298.0 K.

seed-tag
--------
The seed of random number generator is used to positon the atoms/molecules of the buffer gas around the target molecule and generate their velocity distribution according to the chosen temperature. The numbers of each trajectory only depend on the seed and on the trajectory index, so the result does not depend on the number of threads.

Default value: 20162104

dt-tag
------
Time step, in femtosecods (fs).

Default value: 10 fs

skin-tag
--------
Skin size of unit cell used in the Linked-Cell algorithm.

Default value: 0.01 Å

GasBuffer-tag
-------------
Buffer gas selection - helium (He), argon (Ar), nitrogen (N2), carbon dioxide (CO2), or carbon dioxide as a single site (co2).

Default value: He.

Equipotential-tag
-----------------
Ellipsoid type selection. If selected "yes", an equipotential surface is calculated according to the shape of the target molecule. Then, an ellipsoid is fitted to this surface and magnified uniformly in each direction until the equipotential surface fits completely inside the ellipsoid. This procedure is quite time consuming for large systems. If "no" is selected, the calculation of the ellipsoid is based solely on the geometric shape of the target molecule. 

Default value: no. 

Short-range cutoff-tag
----------------------
If sected "yes", a cutoff radius is applied when calculating Lennard-Jones forces. If "no" is selected, the calculation of Lennard-Jones forces is performed on all atoms. 

Default value: yes

LJ-cutoff-tag
-------------

Cutoff radius of Lennard-Jones forces.

Default value: 12.0 Å

Long-range forces-tag
---------------------
If selected "yes", long-range forces (ion-quadrupole forces) are also calculated for N2 and CO2. If "no" is selected, only Lennard-Jones (and ion-induced dipole) forces are calculated. The ion-induced dipole forces only depend on the polarizability option. The output line "Interactions applied" shows the forces really used.

Default value: no


Long-range cutoff-tag
---------------------
If sected "yes", a cutoff radius is applied when calculating long-range forces. If "no" is selected, the calculation of long-range forces is performed on all atoms.

Default value: yes

Coul-cutoff-tag
---------------
Cutoff radius of long-range forces.

Default value: 25.0 Å

polarizability-tag
------------------
If selected "yes", ion-induced dipole forces are also calculated. If "no" is selected,
only Lennard-Jones (and ion-quadrupole) forces are calculated.

Default value: yes for He, no for the other gases

alpha-tag
---------
Polarizability of the buffer gas in Å³, used when polarizability is "yes".

Default value: 0.204956 (He), 1.6411 (Ar), 1.710 (N2) and 2.911 (CO2 and co2)

force-field-tag
---------------
File with the Lennard-Jones parameters of the atom types. The first line is the number of types, the second one a comment, and the others have the symbol, mass (amu), epsilon (kcal/mol) and sigma (Å).

Default value: internal parameters for each buffer gas

.. warning:: 
    MassCCS can also handle other linear buffer molecules like CO2, although the 
    interaction parameters have not been parameterized for CCS calculations using carbon dioxide.

