# =================================================================
# Laconic Fluorescence Analysis Script
# =================================================================
# This script analyzes fluorescence microscopy data from dual-channel imaging
# It processes both Laconic sensor and pHrodo measurements
# Performs background subtraction, photobleaching correction, and pH corrections
# =================================================================

# INPUT FILE REQUIREMENTS
# =================================================================
# 1. File Naming Convention:
#    - Laconic sensor files should be named: [SampleName]_Laconic.csv
#    - pHrodo files should be named: [SampleName]_pHrodo.csv
#    - Each Laconic file must have a matching pHrodo file
#    Example: "Sample1_Laconic.csv" and "Sample1_pHrodo.csv"
#
# 2. Laconic File Format:
#    - CSV file with the following columns:
#    - Column 1: treatments
#    - Column 2: time 
#    - Columns 3-n: mTFP channel measurements (#1_TFP - #n_TFP)
#    - Columns n+2-2n: Venus channel measurements (#n+2_YFP -#2n_YFP)
#    - Last column in each channel should be background measurement (n+1 and 2n+1, respectively)
#
# 3. pHrodo File Format:
#    - CSV file with the following columns:
#    - Column 1: treatments
#    - Column 2: time
#    - Columns 3-11: TRITC (pHrodo) channel measurements (#1_phrodo - #n_phrodo)
#    - Last column should be background measurement
#
# 4. Data Requirements:
#    - Both files must have the same number of time points
#    - Time points must be aligned between Laconic and pHrodo files
#    - Background measurements must be included as the last column
#    - No missing values allowed in measurement columns
# =================================================================
