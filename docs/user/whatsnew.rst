What's New
==========

v5.5.0 (03 December 2026)
-------------------------

Changes
^^^^^^^
* Bug fix for Hardbottom checks when Rubble Mound cells specified and fix garbled output in status.
* Statistics: Fixed several problems with the statistics results. WSE_Min and WSE_Max are initialized correctly (minimum started at zero and maximum could not be negative), WSE_Min_Time is set per cell, and cells that are never wet are written as zero. WSE_Avg, Current_Residual, Flow_Curvature, the average normalized residuals, the average salinity and the mean wave height and period are averaged over the wet steps in each cell. Sediment and wave statistics are finalized for cells that are dry at the end of the period, and sediment net and gross transport are averaged over the number of time steps. Froude_Max_X/Y and the dudx_Max, dudy_Max, dvdx_Max and dvdy_Max datasets use magnitudes. Salinity statistics no longer include dry cells. Corrected the units written for several datasets.
* Statistics: Improved the handling of the statistics periods and cards. The run now stops with an error if a statistics ending time is not later than its starting time, is later than the simulation end time, or if the values on a statistics card cannot be read. A period is written at the first time step on or after its ending time (even if it is not a multiple of the time step), and no one-sample dataset is written at the start time. The update interval on the cards is no longer used, statistics are updated every time step. Removed the non-functional reading of statistics from the hot start, so statistics that began earlier restart at the hot start time. Statistics cards are ignored with a warning for the explicit solution scheme.
* Improved error messages when reading XMDF boundary files (boundary ID file and water level boundary file) and sediment percentile datasets. The messages now include the XMDF error, and files are closed before stopping.
* Fixed the formatting of the 'Unable to ... dataset ... from file' error messages in the XMDF input library (missing closing quote and space).
* The sediment percentile dataset check now opens the XMDF file read-only instead of read-write.
* Bug fix: The sediment percentile dataset check left the XMDF group and file open for every dataset checked. It now closes them, and checks the result of reading the dataset minimum.
* Bug fix: CMS-Wave assigned values to the arrays rk, rkr, eta and dstruc33 before they were allocated, and left work arrays in dfds_inline uninitialized. This crashed coupled runs on Linux and gave a huge wave dissipation (roller overflow) after the first wave step. When the input spectrum file runs out of records, the last spectrum is now used again instead of reading past the end of the file. All arrays allocated in the CMS-Wave source are now set to zero after allocation, as the original static arrays were, because the model reads some elements before they are set and the results depended on leftover memory.
* Hot start no longer uses the Windows copy command to copy the initial condition file, so it also works on Linux. XMDF error messages now report the actual error code (the file was closed first, which reset it). Removed the missing quasi3d files from CMakeLists.txt.
* Fixed the option lookups for BED_LAYER_THICKNESS_INPUT, BED_COMPOSITION_INPUT, BOTTOM_FRICTION_INPUT and SLOPE_LIMITER, which read past the end of their option lists. An unrecognized value now stops with an error that names the card, and the NONE and DYNAMIC options are now recognized.
* A run that ends on an error now exits with a non-zero status so scripts can detect the failure. Non-consecutive node IDs in a 2dm mesh now give one warning instead of waiting for a key press.
* The dot products used by the GMRES solver (adbk and adak) now sum fixed blocks of 1024 elements in a fixed order, so results no longer depend on the number of OpenMP threads or on thread timing (the previous reduction clause added the partial sums in an order that depended on the number of threads). With the GMRES solver, results with 2 or more threads now match the 1-thread results exactly (tested on L08), and run time is unchanged. Results differ slightly from earlier versions (solver-tolerance level).
* Bug fix: The eddy viscosity calculation (flow_eddyvis) adjusted the viscosity next to dry cells and at corner nodes in loops that update values in place, and the copy to the ghost cells before them ran on every OpenMP thread at once. With more than one thread, the viscosity near the boundary between threads, and so the solution, changed from run to run (by a few percent in the L08 test). These steps are now done by one thread in cell order, which gives the same results as a run with one thread.
* CMS-Wave: Added explicit type declarations for 171 names that were typed implicitly, and added IMPLICIT NONE to the four routines that lacked it. omp_get_max_threads is now declared as an integer function. It was an implicitly typed real function, so its integer result could be read incorrectly. Model results are unchanged by the declarations.
* Windows (Intel) build settings: the Release configuration now uses /arch:CORE-AVX2 instead of /arch:SSE3 and /fp:precise instead of /fp:strict, which runs the L05 and L08 tests about 3-6% faster (L10 is unchanged). The program now requires a CPU with AVX2 (Intel Haswell, 2013, or newer, or the AMD equivalent). The test results are bit-identical to the previous settings. The L08 test results were regenerated because the previous ones came from a run that varied from run to run.
* Debug build (Intel): added /IGNORE:4099 to the linker options to remove the 187 'PDB not found' warnings for the XMDF and HDF5 libraries.
* BiCGSTAB solver: the OpenMP sum reductions were replaced by fixed-order block sums (as for GMRES), so the results no longer depend on the number of threads (tested with 1 and 2 threads). The Gauss-Seidel and Gauss-Seidel-SOR solvers now use a colored sweep, described below, and are also independent of the number of threads.
* Solver source files: the Visual Studio projects compiled solvers_lib.f90 while CMake compiled nine separate files (gauss-seidel, iccg, iccgstab, ilu0, ilutp, pbicgstab, pgmres, sip, sparse) with identical code. CMake now also uses solvers_lib.f90, and the nine duplicate files were removed, so each solver routine exists once.
* The Gauss-Seidel and Gauss-Seidel-SOR solvers now sweep the cells in colors (cells of one color have no neighbors of the same color) instead of in a parallel loop that updated values in place. This removes a data race, keeps the sweeps parallel, and makes the results independent of the number of threads and of thread timing (tested on L10: bit-identical with 1 and 2 threads and between runs).
* The GMRES restart (Krylov subspace) dimension can now be set with the new GMRES_RESTART card (aliases GMRES_KRYLOV_DIM and GMRES_KMAX). The default remains 3, so existing results do not change. The norm of the initial residual in each GMRES restart is computed with the same fixed-order block sum as the other dot products (a REDUCTION clause that had been disabled is not used) so the GMRES results stay independent of the number of threads.
* Fixed remaining OpenMP data races found in a full-code audit: the sediment wetting/drying and bed change routines, the avalanche routine and the explicit sediment transport routines wrote to dry or ghost cells and to neighboring cells from several threads at once, and are now restructured as compute-then-gather loops or use atomic or critical updates. Missing PRIVATE loop variables were added in the schemes and explicit advection routines, a missing PARALLEL region wrapper was restored in the explicit sediment code, and an I/O write inside an OpenMP block was fixed.
* Bug fix: The gradient correction in the derivative routines read the gradient array that was being updated by the same loop instead of the saved copy of the gradient, and used a transposed weight index for the y component. This could change the y gradients, and so the results, depending on the cell order and the number of threads.
* Bug fix: A water level boundary time series that ended with NaN values caused a floating invalid exception. The trailing NaN values are now trimmed with a warning. Added missing bounds checks before several time series interpolation calls, a check for time series datasets whose length does not match the time dataset in XMDF boundary files, and case-insensitive file extension checks (for example .XYS). The isnankind, isnansingle and isnandouble functions now use the ieee_is_nan intrinsic because the a/=a test is not reliable with floating point exception trapping.


v5.4.8 (14 September 2026)
--------------------------

Changes
^^^^^^^
* Integrated changes from implicit developer

  * Implement sediment influx (Cohesive/Non-cohesive mixtures) on river boundary
  * A few OpenMP directive improvements
  * A few improvements for stability (relax(8) in flow.f90 amd other)
  * Eliminate oscillations in deep water when using Lund-CIRP formula

* Test each sediment percentile dataset when reading cards to ensure all non-negative values.
* Added function to return specific messages based on XMDF error codes.
* Fix a few issues reading cards with Explicit solution scheme
* Improve diagnostic output for in_xmdf_lib calls.
* Fix for floating overflow in LundCirp sediment transport code for currents.

v5.4.7.3 (09 September 2026)
-------------------------

Changes
^^^^^^^
* Change fractional dataset names from "Datasets/Fraction_01 (1)" to "Datasets/Fraction_S1_L1" for updates in SMS for sediment mapping for readability. Retain previous format for backward compatibility
* Initialize some output logical variables related to sediment mapping.
* (5.4.7.1) Added functionality to write new naming convention for pertinent output datasets.
* (5.4.7.1) Added CF Compliance attributes to output datasets written bed layer thickness, bed layer fractions, and sediment percentiles
* (5.4.7.1) Now writing CF compliance attributes to each solution's root group instead of "PROPRERTIES" group.
* (5.4.7.1) Stop writing CF attributes for vector datasets.  Will implement on separated scalars at a later date.
* (5.4.7.1) Added new function to test a character to see if it is a numeric digit.
* (5.4.7.2) Corrected a few APPEND statements for compiler that is now more strict.
* (5.4.7.2) Added vs2026 solution
* (5.4.7.3) Added missing DEALLOCATE statements in wave code to potentially fix a 'insufficient virtual memory' issue.


v5.4.6 (03 July 2025)
-------------------------

Changes
^^^^^^^
* If hardbottom dataset seems inverted (elevations instead of depths), give warning and write out cells unless there are > 250.
* Fix potential rounding issue on hard bottom check if above Z.  Tel file keeps only 3 significant digits for Z but HB has more.

v5.4.5 (23 June 2025)
-------------------------

Changes
^^^^^^^
* Bug fix - need to test for enabled sediment after reading in cards in prestart
* Enabled XMDF compilation on Linux. Updated workflow to compile CMS including XMDF libraries.
* Add canned test cases for XMDF that should work on Linux or Windows
* Moved third-party libraries from root folder to be under the 'external_libraries' folder.
* Modified CI for CMS-Flow and added a few CMS-Wave tests (still to be added to CI)
* Add extra print line for Hot Start indicating the starting date/time.
* Bug fix in steering for printing out correct timestamp when it has only 8 digits instead of 12.
* Ignore certain Advanced cards if they are already handled. Print warning message.

v5.4.4.4 (19 May 2025)
-------------------------

Changes
^^^^^^^
* Minor changes to wave code to initialize a few variables.
* Added test to ensure initial mixing layer thickness is always less than thicknesses for bed layers.
* Added test for met station wind data import.
* Test fix for divide by zero in SHEARLUND routine.
* Added allocation for Observation and Nest points when using the newest format.
* (5.4.4.1) Bug fix for mixing layer thickness error.
* (5.4.4.2) Handles a '--non-interactive' flag as final argument to avoid the "Press any key to continue" message after errors.
* (5.4.4.3) Bug fix for array out of bounds when nesting is used.
* (5.4.4.4) Bug fix for mixing layer change in 5.4.4.1 when checking after reading in cards. 


v5.4.3 (18 March 2025)
-------------------------

Changes
^^^^^^^
* Optimized ADAK and ADBK dot product routines
* Found that time reference has been set to BCE instead of CE. Changing reference time to CE.


v5.4.2 (17 March 2025)
-------------------------

Changes
^^^^^^^
* Upgraded CMS-Wave variables to Dynamic allocation
* Implemented new extracted boundary condition for use with SMS 13.4+.
* Implemented partial CF compliance by adding HDF5 descriptive attributes for many solution types.
* Bug fix for deep water hard bottom values (deeper than 900m)

v5.4.0 (17 December 2024)
-------------------------

Changes
^^^^^^^
* Initial release for SMS 13.4
* Includes new implementations for CMS-Flow structures (Culverts, Weirs, Tide Gates)


Version 5.3.x
-------------

The What's New list for version 5.3.x is in the 5.3 documentation: `5.3 What's New <https://cms2d.readthedocs.io/en/cms_v5.3/user/whatsnew.html>`_ (also available from the version menu).


Previous changes 
----------------

See CMS-Releases on `CIRP Wiki <https://cirpwiki.info/wiki/CMS_Releases>`_.
