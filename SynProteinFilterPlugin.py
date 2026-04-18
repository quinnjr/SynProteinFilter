import math
import os

import PyIO
import PyPluMA


DEFAULT_ACCESSION = "P37840"  # human alpha-synuclein (SNCA)

FORM_TAGS = {
    "total": None,
    "ps129": ("phospho", "ser129", "s129", "p-s129", "ps129"),
    "oligomer": ("oligomer", "oligomeric", "hmw", "aggregate"),
}

NORMALIZATIONS = ("log2", "log10", "none")


class SynProteinFilterPlugin:

    def input(self, filename):
        self.parameters = PyIO.readParameters(filename)
        prefix = PyPluMA.prefix()
        self.inputpath = os.path.join(prefix, self.parameters["input"])
        self.accession = self.parameters.get("accession", DEFAULT_ACCESSION).strip()
        self.form = self.parameters.get("form", "total").strip().lower()
        if self.form not in FORM_TAGS:
            raise ValueError(
                "SynProteinFilter: unknown form '" + self.form
                + "'. Expected one of: " + ", ".join(sorted(FORM_TAGS))
            )
        self.normalize = self.parameters.get("normalize", "log2").strip().lower()
        if self.normalize not in NORMALIZATIONS:
            raise ValueError(
                "SynProteinFilter: unknown normalize '" + self.normalize
                + "'. Expected one of: " + ", ".join(NORMALIZATIONS)
            )
        self.feature_name = self.parameters.get(
            "feature_name",
            "alpha_synuclein_" + self.form,
        ).strip()
        self.id_column_hint = self.parameters.get("id_column", "").strip()
        self.mod_column_hint = self.parameters.get("mod_column", "").strip()

    def run(self):
        with open(self.inputpath) as fh:
            header = fh.readline().rstrip("\n").split("\t")
            id_idx = self._locate_id_column(header)
            mod_idx = self._locate_mod_column(header)
            intensity_cols = self._locate_intensity_columns(header, id_idx, mod_idx)
            if not intensity_cols:
                raise ValueError(
                    "SynProteinFilter: no sample intensity columns found in " + self.inputpath
                )

            self.samples = [label for _, label in intensity_cols]
            totals = [0.0] * len(intensity_cols)
            for line in fh:
                fields = line.rstrip("\n").split("\t")
                if len(fields) <= id_idx:
                    continue
                if not self._matches_accession(fields[id_idx]):
                    continue
                if mod_idx is not None and self.form != "total":
                    mod_value = fields[mod_idx] if mod_idx < len(fields) else ""
                    if not self._matches_form(mod_value):
                        continue
                for k, (col_idx, _) in enumerate(intensity_cols):
                    if col_idx >= len(fields):
                        continue
                    raw = fields[col_idx].strip()
                    if not raw:
                        continue
                    try:
                        totals[k] += float(raw)
                    except ValueError:
                        continue

        self.values = [self._apply_normalization(v) for v in totals]

    def output(self, filename):
        with open(filename, "w") as out:
            out.write('"","' + self.feature_name + '"\n')
            for sample, value in zip(self.samples, self.values):
                out.write('"' + sample + '",' + _fmt(value) + "\n")

    def _locate_id_column(self, header):
        if self.id_column_hint:
            if self.id_column_hint not in header:
                raise ValueError(
                    "SynProteinFilter: id_column '" + self.id_column_hint
                    + "' not found. Available columns: " + ", ".join(header)
                )
            return header.index(self.id_column_hint)
        for candidate in ("Majority protein IDs", "Protein IDs", "Accession", "UniProt", "ProteinID"):
            if candidate in header:
                return header.index(candidate)
        return 0

    def _locate_mod_column(self, header):
        if self.mod_column_hint:
            if self.mod_column_hint not in header:
                raise ValueError(
                    "SynProteinFilter: mod_column '" + self.mod_column_hint
                    + "' not found. Available columns: " + ", ".join(header)
                )
            return header.index(self.mod_column_hint)
        for candidate in ("Modifications", "Modification", "PTM", "Form"):
            if candidate in header:
                return header.index(candidate)
        return None

    def _locate_intensity_columns(self, header, id_idx, mod_idx):
        cols = []
        for i, name in enumerate(header):
            if i == id_idx or i == mod_idx or not name:
                continue
            if name.startswith("Intensity "):
                cols.append((i, name[len("Intensity "):]))
            elif name.startswith("LFQ intensity "):
                cols.append((i, name[len("LFQ intensity "):]))
        if cols:
            return cols
        for i, name in enumerate(header):
            if i == id_idx or i == mod_idx or not name:
                continue
            cols.append((i, name))
        return cols

    def _matches_accession(self, cell):
        if not cell:
            return False
        tokens = cell.replace(",", ";").split(";")
        return any(self.accession == t.strip().split("-")[0] for t in tokens if t.strip())

    def _matches_form(self, mod_cell):
        tags = FORM_TAGS[self.form]
        if tags is None:
            return True
        lower = mod_cell.lower()
        return any(t in lower for t in tags)

    def _apply_normalization(self, value):
        if self.normalize == "none" or value <= 0:
            return value
        if self.normalize == "log2":
            return math.log2(value + 1.0)
        if self.normalize == "log10":
            return math.log10(value + 1.0)
        return value


def _fmt(value):
    if math.isnan(value) or math.isinf(value):
        return "NA"
    if value == 0:
        return "0"
    return repr(value)
