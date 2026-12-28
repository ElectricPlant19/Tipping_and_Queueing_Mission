# Re-fetches the large Capella-15 Open Data files ignored by Git (>100 MB).
# Collect: CAPELLA_C15_SM_CPHD_VV_20250313220946_20250313220950 (No login required)

$ErrorActionPreference = "Stop"
$dir = Split-Path -Parent $MyInvocation.MyCommand.Path
$u_cphd = "https://capella-open-data.s3.amazonaws.com/data/2025/3/13/CAPELLA_C15_SM_CPHD_VV_20250313220946_20250313220950/CAPELLA_C15_SM_CPHD_VV_20250313220946_20250313220950.cphd"
$u_geo  = "https://capella-open-data.s3.amazonaws.com/data/2025/3/13/CAPELLA_C15_SM_GEO_VV_20250313220946_20250313220950/CAPELLA_C15_SM_GEO_VV_20250313220946_20250313220950.tif"

Write-Host "Downloading Capella-15 PVP ephemeris (12 MB)..."
curl.exe -L -r 12224-12044023 $u_cphd -o (Join-Path $dir "c15.pvp")

Write-Host "Downloading 8000 real X-band pulses over ship (204.8 MB)..."
curl.exe -L -r 839692032-1044492031 $u_cphd -o (Join-Path $dir "c15_ship_8000.sig")

Write-Host "Downloading official Capella GEO TIFF reference (221 MB)..."
curl.exe -L $u_geo -o (Join-Path $dir "c15_official_geo.tif")

Write-Host "Done! Run test_RealSAR_Capella in MATLAB."
