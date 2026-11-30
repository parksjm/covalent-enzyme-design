# Recovery collector attempt02

This new source release corrects missing plotting metadata and stale dataset labels. The original renderer text is preserved in legacy_plot_source.py.txt; original running release was never edited. Sampling histories, Hamiltonians, umbrella inputs and once-only5ps discard remain unchanged.

Qualification:19tests pass,97%newcodecoverage,Ruffpass. The integration test runs realMBAR through unmocked pooled, fullpathPNG/PDF, physicalPNG, pairednativePNG/PDF and finalacceptance; only accepted-loader inputs are synthetic.

Exact full qualification (cwd /data/jpc/covalent-enzyme-design):

```bash
PYTHONPATH=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/sharp03_resolution_20261129/checkpoint_release_attempt02:/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/three_cv_pipeline_qualification_20261129/controller/run_20261129/source:/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/three_cv_pipeline_qualification_20261129/deployment/source_snapshot/src uv run --no-sync pytest -o pythonpath= qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/sharp03_resolution_20261129/checkpoint_release_attempt02 --cov=recovery_io --cov=recovery_checkpoint --cov=recovery_monitor --cov=recovery_physical --cov=recovery_plot --cov=recovery_pairs_plot --cov-report=term-missing
```

Exact unmocked integration:

```bash
PYTHONPATH=/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/sharp03_resolution_20261129/checkpoint_release_attempt02:/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/three_cv_pipeline_qualification_20261129/controller/run_20261129/source:/data/jpc/covalent-enzyme-design/qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/three_cv_pipeline_qualification_20261129/deployment/source_snapshot/src uv run --no-sync pytest -o pythonpath= qmmm/pa6_flipped_model30/12_nterminal_relay/umbrella_sampling/full_path_300K/analysis/sharp03_resolution_20261129/checkpoint_release_attempt02/test_integration.py
```

launch_argv.json contains the exact launcher vector. config.json/source_manifest.json pin imports, inputs and externalBGP implementation. write_checkpoint(data,bound,horizons,frozen,output,conditional_ci=False) accepts separately source-qualified canonical data with complete q/counts/states/config/proofs and explicit perstate horizons, including mixed10/15ps prefixes.

Controlledfirstpoint154histories:122frozen+24at10ps+8pairedactivation04..07at10ps. Its142400frames are a controlleddiagnostic, not the mostextensive canonical dataset. Canonical latest146baseline/replacement24at15ps is separate. Full174common10/15ps checkpoints follow. BGPdiagnostic; physicalbasins, endpointqualification and samplingconvergence unresolved. Nativepaired overlaps are descriptivepoint-only at10ps; no two5psblockCI/equilibrium claim. No conditionalactivation free energy is added to a fullpathbarrier.

Root reviewed exactold/newargv,19tests,fresh52preflight and authorized stopping only read-onlycollectorPID1209279. intentional_replacement.json distinguishes planned collectorSIGTERM/exit143 from MD/chemistryfailure. No MDprocess is signalled. Originalsource/output/status remain preserved.
