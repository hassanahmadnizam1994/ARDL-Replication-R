**# ARDL Model Replication in R**



An R script that replicates the ARDL bounds testing approach used in empirical paper checking (ICT, growth, and CO2 emissions, 1975–2017).



**## Contents**

\* `*ARDL-Replication-R*` - Main R code. Uses simulated data so it runs standalone without external CSVs.



**## Steps Covered**

1\. \*\*Data Prep:\*\* Log transformations of macro variables.

2\. \*\*Unit Root Tests:\*\* ADF tests on levels and first differences.

3\. \*\*ARDL \& Cointegration:\*\* Lag selection via AIC, bounds F-test, and ECM estimation.

4\. \*\*Diagnostics:\*\* Breusch-Godfrey, Breusch-Pagan, Jarque-Bera, and CUSUM tests for all four equations.



**## Running the Code**

Open `*ARDL-Replication-R*` in RStudio and execute. Required packages install automatically if missing.

