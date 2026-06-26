# TAMU-OMS

**TAMU-OMS** is a static web implementation of the Observation Method for Scour workflow. The app supports bridge-location selection, nearby USGS gage screening, event-wise gage weight renormalization, bridge RI history estimation, and Zfuture projection using an exported RI-to-Q ratio regression model.

## Project attribution

Project supported by the Texas Department of Transportation.

Software developed by the research team of [Dr. Jean-Louis Briaud](https://engineering.tamu.edu/civil/profiles/jlbriaud.html) at the Department of Civil and Environmental Engineering, Texas A&M University, with contributions from [Dr. Dongkyun (Dekay) Kim](https://www.hihydrology.com) and Dr. Akhil Anil.

## Static site files

For GitHub Pages, publish the files in this folder:

- `index.html` - main web application.
- `ri_to_q_regression_model.json` - RI-to-Q ratio regression model used by the Zfuture panel.
- `data/ri_series_by_gage.js` - preprocessed event-level RI series loaded by the app.
- `data/tx_50km_lp3_gage_metadata.csv` - candidate gage metadata reference.
- `.nojekyll` - prevents GitHub Pages from applying Jekyll processing.

The app uses OpenStreetMap/Leaflet map tiles from public CDNs, so an internet connection is required for map display.

## GitHub Pages deployment

1. Create a GitHub repository.
2. Copy the contents of this folder to the repository root.
3. Commit and push.
4. In GitHub, go to **Settings → Pages**.
5. Select **Deploy from a branch**.
6. Choose the `main` branch and `/root` folder.
7. Save and wait for GitHub Pages to publish the site.

## Notes for operational expansion

- HUC4/HUC8 are currently assigned from the nearest candidate gage. A future operational version should use WBD polygon overlay.
- Candidate gages can be expanded by distance radius and maximum gage count in the UI.
- The Zfuture panel reads `ri_to_q_regression_model.json` from the same folder as `index.html`. When the app is opened directly as `file://`, the embedded copy inside `index.html` is used as a fallback.
- For large-scale deployment, heavy data loading and model computation should be moved to a backend or precomputed service.
