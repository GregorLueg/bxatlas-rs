---
name: python-style
description: Python coding rules for bxatlas-rs, covering the thin PyO3 wrapper in python/ and the benchmark scripts in benchmarks/. Use this skill whenever writing, editing, or reviewing Python code, including .py files or any code blocks tagged as Python. Covers polars (never pandas), beartype runtime validation, pandera for ETL schemas, click for CLIs, match statements, type annotations, the astral toolchain (uv, ruff, ty), and a strong preference for functional/procedural code over heavy OOP. Apply these rules even when the user does not explicitly mention style.
---

# Python style (bxatlas-rs)

## Hard rules
- Toolchain: `uv` for env and deps, `ruff` for lint and format, `ty` for type checking. No `pip`, no `poetry`, no `black`, no `isort`, no `mypy` unless a project predates this choice.
- Type annotations on every function signature, including private ones. Use PEP 604 unions (`str | int`, `list[str] | None`), not `Union` or `Optional`.
- `@beartype` on every function for runtime type validation. Yes, including private helpers.
- `polars` for tabular data. Never `pandas`. If a third-party returns a `pd.DataFrame`, convert it at the boundary with `pl.from_pandas(...)` and continue in polars.
- `pandera.polars` for schema validation at ETL boundaries (ingestion, asset outputs, anywhere data crosses a trust boundary). Validate, do not just type-hint.
- `click` for CLIs. `@click.group()` at the top, `add_command()` to compose subcommands.
- `pathlib.Path` over `os.path`. Use `Path(p).suffix` not `os.path.splitext`.
- British English in docstrings and comments: `normalise`, `serialise`, `behaviour`.
- Keyword-only arguments via `*` for anything optional or boolean-ish.

## Functional and procedural by default
Python is not Java. Prefer plain functions and modules over classes. A class earns its place only when at least one of the following is true:

1. **It carries state that multiple methods need.** A database connector, a file-handle wrapper, a stateful index.
2. **It crosses a serialisation boundary.** Pydantic models for API requests, Dagster `Config`, anything that gets validated and deserialised from YAML/JSON.
3. **It is a structured record with behaviour.** Config objects with computed properties like `get_ftp_path()` and `get_temp_dir()` that derive from stored fields.
4. **The framework demands it.** Dagster assets, Click subcommands as classes, pytest fixtures.

If none of those apply, write a function. A `DataProcessor` class with a single `process()` method is a function with extra steps. A `ValidatorFactory` is almost always wrong.

### Structured records
For data containers, in order of increasing weight:

- **`dataclass`** for purely internal records with no validation needs. Light, stdlib, no runtime cost beyond a normal class.
- **`pydantic.BaseModel`** for anything that gets validated, serialised, or crosses a process boundary. API requests, config files, anything coming from outside the program.

Use `Field(default_factory=lambda: ...)` for defaults that read environment variables or do anything non-trivial. Plain `Field(default=...)` for static defaults.

### Inheritance
- One level is fine. Two is suspicious. Three means you are writing Java.
- Mixins are acceptable for cross-cutting concerns (`MultiSourceDownloadMixin` adding `iter_source_configs` to several config classes is a legitimate case).
- Prefer composition over inheritance. If a config needs S3 credentials, give it an `s3: S3Config` field rather than inheriting from `S3ConfigBase`.

### Refactoring smell-tests
If you see one of these, push back:

- A class hierarchy where the leaves are all near-identical except for one string. Use a single class with that string as a field.
- `*Manager`, `*Handler`, `*Coordinator`, `*Helper`, `*Service` classes that wrap one function. Just use the function.
- `__init__` that only assigns arguments to `self` with no validation or derived state, paired with one or two methods. This is a closure pretending to be a class. Write a function.
- `@staticmethod` on more than one method of a class. The class is a namespace, not an object. Use a module instead.

## Polars patterns
- Lazy by default. Take `pl.LazyFrame` as input where the caller can compose; materialise with `.collect()` as late as possible, ideally once per pipeline stage.
- Long expression chains are fine and preferred over intermediate variables. Each `.method()` on its own line, indented.
- For column-name conventions, write namespace extensions once and reuse:

```python
@pl.api.register_dataframe_namespace("helpers")
class DataFrameHelpers:
    def __init__(self, df: pl.DataFrame) -> None:
        self._df = df

    def rename_columns_to_snake_case(self) -> pl.DataFrame:
        ...
```

- Pivot-then-`fill_null(False)` is the idiomatic boolean-flag pattern for "which sources contributed this row".

## Pandera schemas
- One schema per public dataframe-returning function. Validate at the end with `Schema.validate(df)` and return the validated frame.
- Use `alias=` for Python-reserved or non-snake_case field names:

```python
class CombinedInteractionOutput(pa.DataFrameModel):
    from_: str = pa.Field(alias="from")
    to: str
    from_intact: bool
```

- Group related schemas at the top of the module under a `# Pandera` section divider. Keep schemas next to the function that produces them, not in a separate `schemas.py`, unless they are shared across modules.

## Beartype
- Decorator goes immediately above the function, below any other decorator that depends on the wrapped signature (e.g. `@click.command` goes above `@beartype` because click introspects the signature).
- Beartype catches the wrong type. Pandera catches the wrong schema. Use both; they cover different failure modes.
- Do not silence beartype with `Any`. If you genuinely cannot type something, write a comment explaining why.

## CLI structure
- Top-level `cli()` group with a module docstring describing the overall pipeline.
- Each subcommand lives in its own module, exported as a `click.Command`. The top-level CLI module just imports and registers them:

```python
@click.group()
def cli() -> None:
    """
    Parent command for X. Use subcommands to do A, B, C.
    """
    pass

cli.add_command(download_data)
cli.add_command(validate_data)
```

- Use `click.option(..., type=click.Path(path_type=Path))` so paths arrive as `Path` not `str`.

## Dispatch and control flow
- `match`/`case` for any dispatch with three or more branches, especially over string tags or file extensions:

```python
match ext:
    case ".parquet":
        return pl.read_parquet(file_path)
    case ".csv":
        return pl.read_csv(file_path)
    case ".tsv":
        return pl.read_csv(file_path, separator="\t")
    case _:
        raise UnsupportedFileFormat(f"Unsupported file format '{ext}'")
```

- Always have a `case _:` arm that raises a descriptive error.

## Error handling
- Custom exception classes per package, defined in one place. Subclass from `Exception`, not `BaseException`. Give them clear names (`TableExists`, `UnsupportedFileFormat`).
- Catch narrow types. `except duckdb.Error as e: raise ValueError(...) from e` is fine; bare `except:` is not.
- Never swallow exceptions silently. If you intend to ignore one, log it and explain why in a comment.

## Docstrings
Pick one style per project and stick to it. Google-style is the default recommendation because it is well-tooled (ruff, sphinx napoleon, mkdocstrings):

```python
def upsert_table(
    duckdb_con: DuckDBPyConnection,
    table_name: str,
    ingestable: str | Path | pl.DataFrame,
    key_columns: list[str],
) -> pl.DataFrame:
    """Insert rows from ingestable that have no matching key in table_name.

    Creates the table from ingestable's schema if it does not already exist.
    Rows whose key_columns values already exist are silently skipped.

    Args:
        duckdb_con: Active DuckLake connection.
        table_name: Target table name.
        ingestable: Source data. File path (parquet/csv/tsv) or DataFrame.
        key_columns: Columns that together form the natural key.

    Returns:
        The source data as a polars DataFrame.

    Raises:
        ValueError: If key_columns are not present in the source data.
    """
```

Every public function gets one. Internal helpers get a one-line summary minimum.

## Imports
- Top of file, three groups separated by blank lines: stdlib, third-party, first-party. Ruff handles ordering automatically with `ruff format`.
- Prefer explicit imports over `from x import *`.
- Module-level globals (constants, schemas) go under a `# Globals` or `# Pandera` section divider with `#` boxes:

```python
###########
# Globals #
###########

INTERACTION_COLUMN_RENAME: dict[str, str] = {"targetA": "from", "targetB": "to"}
```

## SQL safety
- Always parameterise. `duckdb_con.execute(query, params)` with `?` placeholders, never f-string interpolation of user data into SQL.
- Identifiers (table names, column names) cannot be parameterised by DB drivers. If you must template them, validate against a known allowlist or against the actual schema.

## Logging
- Standard `logging` module for libraries. `structlog` if you want structured output.
- Inside an orchestrator like Dagster, use the framework's logger (`context.log.info(...)`). Do not import the orchestrator into library code that should not depend on it.
- Never `print()` in library code. `print` is for scripts and notebooks.

## Project layout
- maturin layout: `python/bxatlas/` holds the package, `python/src/` the PyO3 crate, `python/pyproject.toml` and `python/Cargo.toml` sit next to them. `src/` at the repo root is the Rust core, not Python.
- Tests in `python/tests/`. `pytest` as the runner.
- Benchmark scripts in `benchmarks/` are standalone uv scripts with inline (PEP 723) dependencies.
- `pyproject.toml` declares dependencies and ruff/ty config. No `setup.py`, no `requirements.txt`.
- Pin via `uv lock`. Commit the lockfile.

## Things to refuse to write
- `import pandas`
- `from typing import Optional, Union, List, Dict` (use built-ins and `|`)
- `pip install ...` in instructions (use `uv add` or `uv pip install`)
- Functions without type annotations
- Untyped `**kwargs` that swallow arbitrary keys
- `os.path.join` / `os.path.splitext` when `Path` is available
- f-string SQL with user data
- Bare `except:` or `except Exception:` without re-raise
- `print()` in library code
- A class that exists only to hold one method (write the function)
- `*Factory`, `*Manager`, `*Service`, `*Helper` classes unless the framework actually demands it
- Multi-level inheritance hierarchies (more than one level deep) for plain data
- American spellings
