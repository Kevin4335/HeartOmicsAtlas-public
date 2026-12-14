# Data Update Guide

This document explains how to update the RDS data files used by HeartOmics.

## Data File Locations

| Dataset | File Path | R Server Port |
|---------|-----------|---------------|
| Spatial Transcriptomics | `resources-NEW/spatial_data/fetal_heart_0103_16um_annotated.rds` | 9025 |
| Multiomics | `resources-NEW/multi_omics_data/fetal_heart_multiomics_annotated.rds` | 9026 |
| ACM/VCM/SAN | `resources-NEW/SAN_ACM_VCM/ACM_VCM_SAN_annotated.rds` | 9027 |
| SAN-PCO | `resources-NEW/SAN-PCO/SAN-PCO_annotated.rds` | 9028 |
| Mini-heart | `resources-NEW/Mini-heart/mini_heart_annotated.rds` | 9029 |

## How to Update Data

### Step 1: Upload the new RDS file

Place the new `.rds` file in the appropriate directory. The filename must match exactly (or update the R script).

```bash
# Example: updating spatial data
cp /path/to/new_fetal_heart.rds resources-NEW/spatial_data/fetal_heart_0103_16um_annotated.rds
```

### Step 2: Clear the plot cache (optional but recommended)

Each server caches generated plots. Clear the cache to regenerate plots with new data:

```bash
# Clear all caches
rm -rf /tmp/r_cache_spatial/*
rm -rf /tmp/r_cache_multiomics/*
rm -rf /tmp/r_cache_acm_vcm_san/*
rm -rf /tmp/r_cache_san_pco/*
rm -rf /tmp/r_cache_mini_heart/*
```

### Step 3: Restart the R server(s)

Restart the affected R server to load the new data:

```bash
# Restart ALL R servers
./utils/restart_r_servers.sh

# Or restart a specific server manually:
screen -S spatial -X quit
cd resources-NEW/spatial_data && screen -dmS spatial Rscript Spatial_plot_function_new.R
```

### Step 4: Verify the server is running

```bash
# Check all servers
screen -ls

# Check specific port
lsof -ti:9025  # spatial
lsof -ti:9026  # multiomics
lsof -ti:9027  # acm_vcm_san
lsof -ti:9028  # san_pco
lsof -ti:9029  # mini_heart
```

## Changing the Filename

If the new RDS file has a different name, update the corresponding R script:

| Dataset | R Script to Edit |
|---------|------------------|
| Spatial | `resources-NEW/spatial_data/Spatial_plot_function_new.R` |
| Multiomics | `resources-NEW/multi_omics_data/Multiomics_plot_function_new.R` |
| ACM/VCM/SAN | `resources-NEW/SAN_ACM_VCM/ACM_VCM_SAN_plot_function_new.R` |
| SAN-PCO | `resources-NEW/SAN-PCO/SAN_PCO_plot_function_new.R` |
| Mini-heart | `resources-NEW/Mini-heart/mini_heart_plot_function_new.R` |

Find the `readRDS()` line near the top of the file and update the filename:

```r
# Change this line:
fetal_heart <- readRDS("old_filename.rds")

# To:
fetal_heart <- readRDS("new_filename.rds")
```

Then restart the R server (Step 3).

## Updating Default Images

Default overview images are stored separately. If you need to update them:

```
resources-NEW/spatial_data/Spatial_default_plots.png
resources-NEW/multi_omics_data/Multiomics_default_plots.png
resources-NEW/SAN_ACM_VCM/ACM_VCM_SAN_default_plots.png
resources-NEW/SAN-PCO/SAN_PCO_default_plots.png
resources-NEW/Mini-heart/mini_heart_default_plots.png
```

## Troubleshooting

### Server won't start
- Check R script for errors: `Rscript Spatial_plot_function_new.R` (run directly to see errors)
- Ensure RDS file exists and is readable
- Check if port is already in use: `lsof -ti:9025`

### Plots not updating after data change
- Clear the cache directory for that server
- Restart the R server

### Server crashes after running for days
- This is usually `/tmp` cleanup. The cache fix should handle this automatically.
- Check server logs: `screen -r spatial`

## Quick Reference

```bash
# Full restart (all servers)
./utils/restart_r_servers.sh

# Clear all caches + restart
rm -rf /tmp/r_cache_*/* && ./utils/restart_r_servers.sh

# Check server status
screen -ls && for p in 9025 9026 9027 9028 9029; do echo -n "Port $p: "; lsof -ti:$p >/dev/null && echo "✓" || echo "✗"; done
```
