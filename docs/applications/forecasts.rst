Evaluating Air Quality Forecasts
================================

Experimental near-real-time air-quality verification system
---------------------------------------------------------

Jordan Schnell and Gonzalo Ferrada at NOAA GSL are using MELODIES MONET to evaluate the performance
of a variety of research and operational air quality forecast models including a newly developed
research forecast model called RAP-chem every day in near real time (2-day lag) against AirNow's
surface observations of ozone, PM\ :sub:`2.5`, PM\ :sub:`10`, AERONET aerosol optical depth (AOD) 
measurements, and METAR meteorological observations (2-meter temperature, dew point temperature, 
precipitation, winds and visibility). The `verification website <https://rapidrefresh.noaa.gov/monet_rrfs_verif/>`__
is updated daily.

The website includes a modernized, fully interactive, site-based verification dashboard (see example below)
that includes multiple experimental and operational models, such as RRFSv1, HRRRv4 (HRRR-Smoke), cheMPAS-Fire, 
FWx-nest, UFS-AQM, GEFS-Aerosols, and UFS-Chem. The dashboard also includes different observations used as 
reference: NOAA's Hazard Mapping System (HMS), which includes fire detections from VIIRS and GOES; 
hourly-aggregated layers of AOD from VIIRS and TEMPO, and NASA's daily-aggregated visible imagery from 
VIIRS (NOAA-20 and -21).

.. figure:: /_static/figures/dashboard_example.png
   :width: 90%
   :align: center
   :alt: Example of the interactive verification dashboard

   Example of the site-based verification dashboard.

Individual surface observations and model data are shown as fully interactive plots (time series)
that can be saved either as CSV data file or PNG figure (example below). In addition, 2-D spatial 
maps of the VIIRS or TEMPO AOD can be saved as PNG figures.

.. figure:: /_static/figures/dashboard_time_series.png
   :width: 100%
   :align: center
   :alt: Example of time series when saved as PNG

   Time-series figures for AirNow stations in Boise, ID, and Billings, MT, when saved as PNG.

The workflow to produce this analysis and dashboard using MELODIES MONET is available in this 
`GitHub repository <https://github.com/GonzaloFerrada-NOAA/melodies-monet-verification>`__. This
workflow also produces static images (not included in the dashboard) that compares AOD from the 
models against VIIRS and TEMPO observations:

.. figure:: /_static/figures/dashboard_viirs_aod.png
   :width: 100%
   :align: center
   :alt: VIIRS AOD verification

   VIIRS AOD verification: Top panels show AOD. Bottom panels show number of VIIRS observations within period and bias relative to observation.

This near-real-time verification system of fire weather and atmospheric composition models helps
GSL scientists to promptly detect model biases and develop solutions in these models. In the example
above, the experimental cheMPAS-Fire model was systematically underestimating AODs. Scientists 
discovered a bug in the code that calculates AOD. The issue was fixed and now that model produces
accurate AOD fields.


