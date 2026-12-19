================================================================================
Title: A Clearer View of HAT-P-1 b: JWST Nirspec G395h Reveals Water, 
       Carbon Dioxide, and Possibly Hydrogen Sulfide 
Authors: Ashtari R., Schmidt S.P., Fu G., Verma A., Sing D.K., Stevenson K.B., 
         Goyal J., Bennett K.A., Lothringer J.D., Lustig-Yaeger J., 
	 Mukherjee S., Gascon C., Allen N.H., McCreery P., Wang L.-C., 
	 Mak M.T., Sotzen K.S., Ramos Rosado L.M., Mayne N.J. 
================================================================================
Description of contents: This archive contains the three independently reduced 
 JWST NIRSpec/G395H transmission spectra of HAT-P-1 b used in Figure 2 of the 
 article. The observations are part of JWST GO 5924, the Exoplanet Grand 
 Tour Spectroscopic Survey.

 The spectra were produced with the Eureka!, FIREFLy, and Tswift reduction
 pipelines and are provided together in a single machine-readable table. All
 three products share the same 106-channel wavelength grid from 2.886 to
 5.133 um. The NIRSpec NRS1/NRS2 detector gap is represented by the absence
 of channels between 3.706 and 3.833 um; no values have been interpolated
 across the gap.
	
System requirements: The file is formatted according to the machine
    readable format used by the AAS Journals and CDS/VizieR. Specific
    information on the structure of MRT files can be found at:

        AAS: https://journals.aas.org/mrt-overview/
        CDS: http://cds.u-strasbg.fr/doc/catstd.htx

    These files can be read in python using the astropy package:

        from astropy.table import Table
        data = Table.read("dbf1.txt", format="ascii.cds")

    or with the most recent version of TOPCAT (> Version 4.8)

Additional comments: The table provides the numerical data behind Figure 2, 
 which directly compares the HAT-P-1 b NIRSpec/G395H transmission spectra 
 from the three independent reduction pipelines. The accompanying article 
 documents the calibration, extraction, and light-curve fitting choices 
 for each pipeline.  The Eureka! spectrum is used as the primary spectrum 
 in the atmospheric retrieval analysis, while FIREFLy and Tswift provide 
 independent checks on reduction robustness.

================================================================================
