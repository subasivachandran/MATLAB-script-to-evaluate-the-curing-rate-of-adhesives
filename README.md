# Estimating adhesive cure from DSC curves

This MATLAB project uses differential scanning calorimetry (DSC) data to estimate how far an adhesive has cured at a selected temperature. The central calculation compares the area accumulated up to that temperature with the total reaction peak area.

## From measurement to result

1. Read the temperature and DSC signal from each input spreadsheet.
2. Locate the reaction peak and estimate its start and end temperatures. Inspect the plotted baseline and the marked points.
3. Enter a temperature of interest. The script calculates the partial area as a percentage of the total peak area.
4. Review the plots and compare the peak temperatures and degree of cure across specimens in the results workbook.

## Files

| File | Role |
| --- | --- |
| [test.m](test.m) | Main analysis, interactive temperature selection, plots and Excel export |
| [extrapolation.m](extrapolation.m) | Separate example for interpolating zero crossings in a DSC signal |
| [forloop.m](forloop.m) | Experiments with MATLAB table construction |
| [testdata.xlsx](testdata.xlsx), [testdata1.xlsx](testdata1.xlsx), [testdata3.xlsx](testdata3.xlsx) | Sample input workbooks |
| `untitled.fig` | Saved MATLAB figure |

## Running the main analysis

Use MATLAB with spreadsheet import support. In a working copy, make the folder containing the sample workbooks the current directory and run `test.m`. Select that same directory in the folder picker. The script lists spreadsheets from the selected folder and reads them by filename.

Check that the first two numeric columns represent temperature in °C and heat flow in mW/mg. Move any previous `Results.xlsx` out of the input folder before repeating the analysis.

## Interpreting the estimate

The output is a degree of cure expressed as a percentage. Baseline choice, peak boundaries and overlapping reactions can change the estimate. Review each curve before comparing values across samples.
