Stand-alone CMS-Wave test with a single spectrum (half plane, 107 x 117 grid, no nesting cells, no structures).

Purpose: a wave-only run (CMS2D_v5.5.exe "Half Plane-Single Spectrum.sim") uses each spectrum in the
energy file once and then ends. The energy file holds one case (201804050000), so the run must write one
case to the .wav file and finish with END OF SIMULATION in CMS_DIAG.txt in a few seconds.

Background: in version 5.5.0 the last spectrum was read again and again in a stand-alone run, so it never
finished and the .wav file kept growing (fixed in 5.5.0.1). The last spectrum is reused only in steering
mode, until the flow model is complete.

Origin: the model from the CMS 5.5 issue (Mantis 16408) as exported by SMS. The output files are not kept.
