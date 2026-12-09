# VASP-infrared-intensities
A script for extraction of infrared intensities from VASP calculations.

The script has been refactored by A. Zaichenko using python3. The legacy bash version by David Karhánek
 ->  
 -> **[this github.com location](https://github.com/dakarhanek/VASP-infrared-intensities/) or [DOI 10.5281/zenodo.3930989](https://dx.doi.org/10.5281/zenodo.3930989) hereafter**.

is avaliable in folder `legacy`.

---

intensities.sh
==========
Only starter in current version.

USAGE
---------------
Execute `intensities.sh` in folder with OUTCAR file 

`intensities.sh -surface [1,2,3]` for an application of the surface selection rules with the surface normal in x, y or z direction. 

imaginary modes are printed with negative frequencies

REQUIREMENTS
---------------
`OUTCAR` has to contain results of frequency calculation and charges in the VASP format of Born effective charges

python >= 3.10.x
