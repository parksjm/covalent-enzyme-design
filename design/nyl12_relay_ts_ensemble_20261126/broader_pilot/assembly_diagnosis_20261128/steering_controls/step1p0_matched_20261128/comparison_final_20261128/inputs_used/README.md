# Exact prediction inputs used in the matched comparison

The YAML-named files contain valid JSON syntax. Copies are byte-identical to
the input files in the retained native commands. For each sequence, the two
seed runs used identical input bytes; the RNG seed and `--step_scale` are CLI
arguments. All inputs specify four alpha chains, four beta chains and four
zwitterionic PA6 L4 molecules with precomputed paired MSAs.

- [WT](WT_actual_seed_2026112802.yaml)
- [Design03](relay_prot101_03_actual_seed_2026112801.yaml)
- [Design07](relay_prot101_07_actual_seed_2026112801.yaml)
- [All six exact commands, original paths and SHA-256 values](manifest.json)

## Complete WT input (verbatim)

```json
{
  "version": 1,
  "sequences": [
    {
      "protein": {
        "id": [
          "A",
          "B",
          "C",
          "D"
        ],
        "sequence": "MAASSTDNILHFDFPEVQIGTAINPEGPTGITLFYFPKGVQASVDIQGGSVGTFFTQEKMQQGEAYLDGVAFTGGGILGLEAVAGAVSSLFADQTKNEVQFRRMPLISGAVIFDYTPRQNMIYPDKALGQKAFAALSAGQFVQGRHGAGVSASVGKLLRDGFQLAGQGGAFAQIGKTKIAVFTVVNAVGVILDEKGEVIYGLPKGATKQTLNQQVTELLQQPKKPFWPEPKN",
        "msa": "/data/jpc/covalent-enzyme-design/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/original_backbone_followup_0507_20261128/prediction/msas/WT/alpha_paired.csv"
      }
    },
    {
      "protein": {
        "id": [
          "E",
          "F",
          "G",
          "H"
        ],
        "sequence": "TTLTIVITNEKLAPRHLKQLGRQVHHALSQVIHPYATILDGDVLYTVSTRSIESDLYAPGADIESDLNAKFIYLGMVAGELAKQAVWSAVGYSHRP",
        "msa": "/data/jpc/covalent-enzyme-design/design/nyl12_relay_ts_ensemble_20261126/broader_pilot/original_backbone_followup_0507_20261128/prediction/msas/WT/beta_paired.csv"
      }
    },
    {
      "ligand": {
        "id": [
          "I",
          "J",
          "K",
          "L"
        ],
        "smiles": "[NH3+]CCCCCC(NCCCCCC(NCCCCCC(NCCCCCC([O-])=O)=O)=O)=O"
      }
    }
  ]
}
```
