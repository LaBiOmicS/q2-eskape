import qiime2.plugin.model as model

from ._methods import LEVELS


class NumericTableFormat(model.TextFileFormat):
    """Tab-separated table: an ID column followed by numeric columns; empty
    fields represent missing values (NaN)."""

    def _validate_(self, level):
        max_lines = {"min": 100, "max": None}[level]
        with self.open() as fh:
            header = fh.readline().rstrip("\r\n")
            if not header:
                raise model.ValidationError("File is empty.")
            columns = header.split("\t")
            if len(columns) < 2:
                raise model.ValidationError(
                    "Header line must be tab-separated with an ID column "
                    "followed by at least one value column."
                )
            for line_no, line in enumerate(fh, start=2):
                if max_lines is not None and line_no > max_lines + 1:
                    break
                line = line.rstrip("\r\n")
                if not line:
                    continue
                fields = line.split("\t")
                if len(fields) != len(columns):
                    raise model.ValidationError(
                        "Line %d has %d fields, expected %d."
                        % (line_no, len(fields), len(columns))
                    )
                for value in fields[1:]:
                    if value == "":
                        continue
                    try:
                        float(value)
                    except ValueError:
                        raise model.ValidationError(
                            "Line %d: non-numeric value %r." % (line_no, value)
                        )


class EskapeIndicesFormat(NumericTableFormat):
    pass


EskapeIndicesDirectoryFormat = model.SingleFileDirectoryFormat(
    "EskapeIndicesDirectoryFormat",
    "ebi_indices.tsv",
    EskapeIndicesFormat,
)


class EskapeProfileFormat(NumericTableFormat):
    pass


EskapeProfileDirectoryFormat = model.SingleFileDirectoryFormat(
    "EskapeProfileDirectoryFormat",
    "eskape_profile.tsv",
    EskapeProfileFormat,
)


class EskapeSensitivityFormat(NumericTableFormat):
    pass


EskapeSensitivityDirectoryFormat = model.SingleFileDirectoryFormat(
    "EskapeSensitivityDirectoryFormat",
    "ebi_sensitivity.tsv",
    EskapeSensitivityFormat,
)


class EskapeMappingFormat(model.TextFileFormat):
    """Per-feature taxonomic and EUCAST weight audit table."""

    REQUIRED_COLUMNS = (
        "Feature ID",
        "Taxon",
        "ESKAPE_Group",
        "Resolution",
        "P_EUCAST",
        "w_res",
        "Effective_Weight",
    )

    def _validate_(self, level):
        max_lines = {"min": 100, "max": None}[level]
        with self.open() as fh:
            header = fh.readline().rstrip("\r\n")
            if not header:
                raise model.ValidationError("File is empty.")
            if "\t" not in header:
                raise model.ValidationError("Header line must be tab-separated.")
            columns = [c.strip() for c in header.split("\t")]
            missing = [c for c in self.REQUIRED_COLUMNS if c not in columns]
            if missing:
                raise model.ValidationError(
                    "Header missing required column(s): %s." % ", ".join(missing)
                )
            for line_no, line in enumerate(fh, start=2):
                if max_lines is not None and line_no > max_lines + 1:
                    break
                line = line.rstrip("\r\n")
                if not line:
                    continue
                fields = line.split("\t")
                if len(fields) != len(columns):
                    raise model.ValidationError(
                        "Line %d has %d fields, expected %d."
                        % (line_no, len(fields), len(columns))
                    )


EskapeMappingDirectoryFormat = model.SingleFileDirectoryFormat(
    "EskapeMappingDirectoryFormat",
    "eskape_mapping.tsv",
    EskapeMappingFormat,
)


class EucastWeightsFormat(model.TextFileFormat):
    """Tab-separated user-supplied intrinsic resistance weights table with
    mandatory columns ``eskape_group``, ``taxon``, ``level`` (species|genus),
    and ``weight`` (non-negative float)."""

    REQUIRED_COLUMNS = ("eskape_group", "taxon", "level", "weight")

    def _validate_(self, level):
        max_lines = {"min": 100, "max": None}[level]
        with self.open() as fh:
            header = fh.readline().rstrip("\r\n")
            if not header:
                raise model.ValidationError("File is empty.")
            columns = [c.strip() for c in header.split("\t")]
            missing = [c for c in self.REQUIRED_COLUMNS if c not in columns]
            if missing:
                raise model.ValidationError(
                    "Header must be tab-separated and contain %s; missing: %s."
                    % (", ".join(self.REQUIRED_COLUMNS), ", ".join(missing))
                )
            idx = {c: columns.index(c) for c in self.REQUIRED_COLUMNS}

            for line_no, line in enumerate(fh, start=2):
                if max_lines is not None and line_no > max_lines + 1:
                    break
                line = line.rstrip("\r\n")
                if not line.strip():
                    continue
                fields = line.split("\t")
                if len(fields) != len(columns):
                    raise model.ValidationError(
                        "Line %d has %d fields, expected %d."
                        % (line_no, len(fields), len(columns))
                    )
                if not fields[idx["eskape_group"]].strip():
                    raise model.ValidationError(
                        "Line %d has an empty eskape_group." % line_no
                    )
                if not fields[idx["taxon"]].strip():
                    raise model.ValidationError(
                        "Line %d has an empty taxon." % line_no
                    )
                tax_level = fields[idx["level"]].strip().lower()
                if tax_level not in LEVELS:
                    raise model.ValidationError(
                        "Line %d: invalid level %r. Valid: %s."
                        % (line_no, tax_level, ", ".join(LEVELS))
                    )
                try:
                    w = float(fields[idx["weight"]].strip())
                except ValueError:
                    raise model.ValidationError(
                        "Line %d: non-numeric weight %r."
                        % (line_no, fields[idx["weight"]])
                    )
                if w < 0:
                    raise model.ValidationError(
                        "Line %d: weight must be non-negative (got %r)."
                        % (line_no, w)
                    )


EucastWeightsDirectoryFormat = model.SingleFileDirectoryFormat(
    "EucastWeightsDirectoryFormat",
    "eucast_weights.tsv",
    EucastWeightsFormat,
)
