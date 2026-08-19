# SynProteinFilter

Extract alpha-synuclein (or any specified UniProt accession) from a proteomics
quantification table and emit a PluMA-standard sample×feature CSV that chains
into downstream plugins (`DESeq`, `Limma`, `LEfSe`, ML classifiers, `PlotROC`).

**This is a research tool, not a clinical diagnostic.**

## Input

A tab-separated proteomics quantification table. Recognized out of the box:

- MaxQuant `proteinGroups.txt` (columns `Majority protein IDs`, `Intensity <sample>`, `LFQ intensity <sample>`, optional `Modifications`)
- MSstats wide-format protein tables
- Any TSV with a UniProt-ID column and per-sample intensity columns

## Parameters (`parameters.synprotein.txt`, tab-delimited)

| Key | Required | Default | Meaning |
|---|---|---|---|
| `input` | yes | — | Path to proteomics TSV (relative to pipeline `Prefix`) |
| `accession` | no | `P37840` | UniProt accession to extract (default: human alpha-synuclein) |
| `form` | no | `total` | `total`, `ps129`, or `oligomer`; when non-total, rows are also filtered by the modifications column |
| `normalize` | no | `log2` | `log2`, `log10`, `none` |
| `feature_name` | no | `alpha_synuclein_<form>` | Column label in the output matrix |
| `id_column` | no | auto | Override the protein-ID column name |
| `mod_column` | no | auto | Override the modifications column name |

## Output

Comma-separated sample×feature matrix with a leading empty column (matches
`plugins/DESeq2TXT/example/taxa.csv` exactly so downstream plugins need zero
changes):

```
"","alpha_synuclein_total"
"PD_001",21.34
"PD_002",20.98
"CTRL_001",18.40
```

## Example

Symlink this repo into `PluMA/plugins/` (see `Parkinsons/README.md`), then run
the pipeline via the compiled `pluma` binary from the `PluMA/` root:

```
cd PluMA/plugins
ln -sfn ../../SynProteinFilter SynProteinFilter

cd ..
scons
./pluma plugins/SynProteinFilter/example/config.txt
```

See `example/` for a synthetic MaxQuant-style fixture with 3 PD and 3 control
samples.

## Limitations

- Expects already-quantified input; does not perform peak picking or search.
- Aggregates matched rows by summation before normalization; if you need
  isoform-resolved output, filter upstream.
