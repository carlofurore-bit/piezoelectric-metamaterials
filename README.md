# Flexural waves in piezoelectric metamaterials

How does switching an electrical circuit change the waves that pass through a beam? This six-part study compares MATLAB beam models and COMSOL simulations with measured transverse velocities. It follows the travelling-shunt option for Points 5 and 6.

## Main findings

- **Spatial periodicity.** Folding a uniform beam into a 72 mm cell creates a zigzag with no gap. Switching every third patch pair to negative capacitance introduces a stiffness pattern that opens a predicted gap near 10 kHz.
- **Travelling modulation.** Reversing both wave and modulation directions mirrors the predicted dispersion. With a fixed source, reversing the switching sequence can raise or lower the transmitted carrier depending on frequency.
- **Experimental limit.** At 10.5 kHz the measured wavenumber was 184 rad/m, compared with 182 in MATLAB and 186 in COMSOL. Over the first 6 ms, changing modulation from −2 to +2 kHz reduced the measured narrowband carrier level by 7.86 dB. Both models predicted an increase. Matching the wavelength alone does not establish accurate transmission.

## Run the study

Install Git LFS before cloning so the COMSOL models and UNV records download with the code.

~~~sh
git lfs install
git clone https://github.com/carlofurore-bit/piezoelectric-metamaterials.git
cd piezoelectric-metamaterials
git lfs pull
~~~

In MATLAB, set the current folder to the directory containing each entry script. Keep the directory layout intact. Points 5 and 6 use the nested **Option 1 - Travelling shunts** folders. Run each script separately. The scripts use shared functions from Points 1 and 2 and read the supplied data by relative path.

| Report | Question | MATLAB entry point |
| --- | --- | --- |
| [1. Periodic cell](Point%201/Point%201%20report.pdf) | How do short and open circuits change dispersion? | `run_project_point1` |
| [2. Calibration](Point%202/Point%202%20-%20Flexural%20dispersion%20report.pdf) | Which capacitance best fits the uniform scans? | `run_project_point2` includes the fit |
| [3. Circuit design](Point%203/Point%203%20report.pdf) | How do resistance, inductance and capacitance affect tuning and stability? | `run_project_point3` |
| [4. Finite array](Point%204/Point%204%20-%20Finite%20array%20report.pdf) | How much vibration reaches the end of the array? | `run_project_point4` |
| [5. Travelling stiffness](Point%205/Option%201%20-%20Travelling%20shunts/Travelling%20shunts%20report.pdf) | How do static and moving patterns differ? | `run_project_point5_folding`, then `run_project_point5_option1` |
| [6. Measurements](Point%206/Option%201%20-%20Travelling%20shunts/Point%206%20travelling-shunt%20comparison.pdf) | Can the models predict which direction transmits more? | `run_project_point6_option1` |

Open **Switching sequence.html** in Point 5 and **Measured velocity.html** in Point 6 locally in a browser. The first illustrates the switching law. The second plays separately normalized experimental scans. Use the reported levels for amplitude comparisons.

The Point 1 COMSOL file contains the periodic cell. Point 5 contains four transient models for 8.4 and 10.5 kHz excitation with ±2 kHz switching. The MATLAB comparisons use saved CSV results and do not launch COMSOL.

## Data and assumptions

The 13 supplied UNV files include two uniform scans, seven broadband reference and modulation scans, and four narrowband scans. OFF denotes open circuit and ON connects a fixed negative capacitance. Short circuit is a theoretical reference. The frozen OFF–OFF–ON pattern is assumed because the velocity records lack a switch trigger.

The project adopts 6.70 nF for the free patch capacitance. The dynamic benchmark uses the published 27.5% stiffness contrast. The project-derived estimate is 28.3%. The reports distinguish these calibrations.

The travelling modulation follows [Marconi et al., Physical Review Applied 13, 031001 (2020)](https://doi.org/10.1103/PhysRevApplied.13.031001). The supplied measurements and third-party utilities retain their original ownership. Check redistribution permissions before making this repository public.
