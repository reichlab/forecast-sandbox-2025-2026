# sync_flusight

Keeps the data this sandbox borrows from [cdcepi/FluSight-forecast-hub](https://github.com/cdcepi/FluSight-forecast-hub) current during an ongoing season:

- `target-data/oracle-output.csv`: copied as-is from FluSight. The dashboard's eval page scores against this file, so new weeks get scored only after a refresh.
- `model-output/FluSight-baseline/`: FluSight-baseline forecasts filtered to what this hub accepts (quantile output, horizons 0–3, `wk inc flu hosp` and `wk inc flu prop ed visits`, and the hub's locations). The eval page uses this as the relative-skill baseline, so every round you want relative WIS for needs a baseline file.

The `Sync FluSight data` workflow (`.github/workflows/sync-flusight.yaml`) runs this every Thursday at 15:00 UTC, after FluSight's Wednesday target-data update. When anything changed, it validates the new baseline files and opens a pull request from the `automation/sync-flusight` branch, or updates that PR if it's still open. Review and merge it as usual. To sync sooner, use "Run workflow" on the workflow's page in the Actions tab.

The workflow needs "Allow GitHub Actions to create and approve pull requests" turned on under Settings > Actions > General; without it the run fails with a link to the synced branch.

To run it by hand from the hub root instead:

```bash
python3 src/sync_flusight/sync_flusight.py
```

The script uses only the standard library. By default it fetches baseline files for reference dates from `2026-10-10` up to the coming Saturday (FluSight publishes a Saturday's baseline on the Wednesday before) that are listed in `hub-config/tasks.json` and missing locally. Use `--since`, `--overwrite`, `--skip-oracle` or `--skip-baseline` to change that.

The fan chart's observed-data JSON files live on the dashboard repo's `ptc/data` branch and are synced separately; see that repo's `src/sync_ptc_targets.py`.
