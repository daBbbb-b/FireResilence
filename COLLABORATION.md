# Collaborator quick start

The proposal asks: **How do wildfire hazard exposure and road network structure jointly influence community vulnerability in Berkeley Hills?** We aim to characterize 1.5 km squares using fire-driven network trajectories alongside socioeconomic attributes, then explore vulnerability patterns and community types. The current Berkeley–Oakland prototype verifies the workflow; the Berkeley Hills analysis boundary remains to be defined.

Next priorities are to run a suitable wildland–urban fire simulator with the required multi-source data, explore additional network indicators and data, and develop indicators specific to the unfolding fire process.

## Read and explore

- Research idea: [README_RESEARCH.md](README_RESEARCH.md).
- Methods and limitations: [README_RESEARCH_DETAILED.md](README_RESEARCH_DETAILED.md).
- Implementation and data sources: [README.md](README.md).
- Interactive results: download [wildfire_grid1500_map.zip](output/grid1500/share/wildfire_grid1500_map.zip), extract the entire archive, then open `explorer.html` in a desktop browser. Keep `assets/` beside the HTML. No Python or internet connection is required to view the map.
- Figures: `output/grid1500/figures/`.
- Scenario metrics and Monte Carlo summaries: `output/grid1500/summaries/all_metrics.csv` and `monte_carlo_summary.csv`.

These are independent fire scenarios for each square, not one regional wildfire. The current model measures simplified road-network degradation and population exposure; it does not simulate actual evacuation or casualties.

## Reproduce the pipeline

Use Python 3.11 or newer, preferably in a separate environment. From the repository root:

```powershell
python -m pip install -r requirements.txt
python -B -m unittest src.test_pipeline -v
python -B -m src.run all --limit 1
```

After checking one square, run all squares with `python -B -m src.run all`.
The first run downloads public data and requires internet access. Raw data, processed networks, and simulation intermediates are excluded from Git and are recreated under `data/`, `output/`, and `temp/`. Download availability and upstream changes can affect reproduction; the committed configuration and source document the current method, but this repository is not an archived copy of all inputs.

`run.ps1` defaults to the original author's local Python environment. On another computer, use the commands above or explicitly pass your interpreter with `-Python`.

## Work together

Create a branch for changes and open a pull request for discussion. Keep simulation settings in `configs/default.json` and explain any methodological changes in the research documentation. When results change, regenerate summaries, figures, and the offline map package before committing updated outputs.

Raw source data retain their providers' terms. OSM-derived content is attributed to OpenStreetMap contributors under ODbL; Census and CAL FIRE sources are linked in README.md. No software license is selected yet.

For a private GitHub repository, the owner can invite a collaborator through the repository's access settings using their GitHub username. Sharing a repository link alone does not grant access.
