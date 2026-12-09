# modAssembly equilibrium model

MATLAB scripts and experimental yield data accompanying the equilibrium modeling in the modAssembly manuscript (Figure 2b and Supplementary Note 1). The companion [modZN](https://github.com/Renruohan/modZN) software designs overlaps and PCR primers.

## Files

| File | Purpose |
| --- | --- |
| `fitting_main_file_combined.m` | Fit hybridization free energies to two-fragment yield measurements and generate a parity plot. |
| `TCYield_conc_T_4h.txt` | Tab-delimited numeric input for the fitting script. |
| `Equilibrium_modAssembly_linear_no_end_connections_f.m` | Simulate linear assembly with no connections between the terminal segments (Supplementary Table 8). |
| `Equilibrium_modAssembly_linear_end_connections_f.m` | Simulate linear assembly allowing terminal-segment connections (Supplementary Table 9). The model does not explicitly simulate loop closure. |

## Running the analysis

The manuscript reports MATLAB R2024a. The fitting script uses `fmincon` from Optimization Toolbox. Open this folder as the MATLAB current folder and run the script for the analysis of interest:

```matlab
fitting_main_file_combined
```

Run either equilibrium script independently by entering its filename without the `.m` extension in MATLAB. The scripts contain their own model parameters. The fitting script reads the data file by its exact name from the current folder and uses randomized starting points.

## Data columns

The input has no header. Columns 1 through 4 give time (minutes), temperature (degrees Celsius), overlap length (base pairs), and fragment concentration (nM). Columns 5 through 7 give the three replicate yields (%), and column 8 gives the mean yield (%) used for fitting.
