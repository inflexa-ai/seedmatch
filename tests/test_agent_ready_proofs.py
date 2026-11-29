"""Executable proofs for Part 1 of the Agent-Ready Package Standard 1.0."""

import ast
import dataclasses
import hashlib
import importlib
import importlib.resources
import inspect
import os
import pkgutil
import re
import shutil
import stat
import subprocess  # noqa: TID251
import sys
import textwrap
import tomllib
import warnings
from pathlib import Path
from urllib.parse import urlsplit

import numpy as np
import pandas as pd
import pytest
from fetch.memory_client import MemoryClient, Route
from helpers import DATA, GUIDE, exactly, sirna_de, sirna_seqs

import seedmatch
from seedmatch import (
    Alternative,
    CompensatoryOptions,
    EcdfTest,
    FeatureType,
    FullSearchOptions,
    FullSearchRangesOptions,
    Guide,
    InputError,
    Reference,
    ReportOptions,
    SearchOptions,
    Seed,
    SeedMatchError,
    SeedMatchWarning,
    SequenceSet,
    TranscriptFilter,
    WobbleBulgeOptions,
    _pool,
    annotate_seed_counts,
    assign_groups,
    count_matches,
    e_value_null,
    ecdf_test,
    filter_de,
    find_matches,
    kmer_counts,
    match_distances,
    read_deseq2_table,
    read_fasta,
    read_mirdb,
    read_string_links,
    read_trrust,
    seed_match_report,
    trrust_scores,
)
from seedmatch import evalue as evalue_module
from seedmatch.errors import FetchError
from seedmatch.fetch import FetchOpts, fetch_resource  # noqa: TID251
from seedmatch.fetch.cli import main as fetch_cli_main  # noqa: TID251
from seedmatch.plot import plot_ecdf
from seedmatch.resources import REGISTRY, Entry, Group, Resource

ROOT = Path(__file__).resolve().parents[1]
ANNOTATION = DATA / "annotation"
NETWORK_MODULES = ("urllib.request", "http.client", "ssl", "urllib3", "requests", "httpx")
THREAD_ENV_VARS = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_MAX_THREADS",
    "RAYON_NUM_THREADS",
    "LOKY_MAX_CPU_COUNT",
)


def _run_python(code: str, *, env: dict[str, str] | None = None, cwd: Path | None = None):
    return subprocess.run(  # noqa: S603
        [sys.executable, "-c", code],
        capture_output=True,
        text=True,
        check=False,
        env=env,
        cwd=cwd,
    )


def _chmod_tree(root: Path, mode_dir: int, mode_file: int) -> None:
    for dirpath, _dirnames, filenames in os.walk(root, topdown=False):
        for filename in filenames:
            (Path(dirpath) / filename).chmod(mode_file)
        Path(dirpath).chmod(mode_dir)


def test_net_01_core_runs_without_network():
    # pytest-socket disables all sockets in this process; the child check also confirms no HTTP/TLS
    # or fetch module is loaded while running the core pipeline.
    code = textwrap.dedent(
        f"""
        import sys
        from pathlib import Path
        import seedmatch as sm

        seqs = sm.read_fasta(Path({str(DATA / "Test_seqs.fa")!r}))
        guide = sm.Guide({GUIDE!r})
        counts = sm.count_matches(guide.target(sm.Seed.MER7M8), seqs)
        assert counts.sum() > 0
        banned = {(*NETWORK_MODULES, "seedmatch.fetch")!r}
        loaded = sorted(
            m for m in sys.modules if any(m == b or m.startswith(b + ".") for b in banned)
        )
        print(loaded)
        """
    )
    result = _run_python(code)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "[]"


def test_net_02_core_does_not_import_fetch():
    banned = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["tool"]["ruff"][
        "lint"
    ]["flake8-tidy-imports"]["banned-api"]
    assert "seedmatch.fetch" in banned
    result = _run_python("import sys, seedmatch; print('seedmatch.fetch' in sys.modules)")
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == "False"


def test_net_03_downloads_pin_https_size_and_digest(tmp_path):
    assert REGISTRY
    for entry in REGISTRY:
        for resource in entry.resources:
            assert urlsplit(resource.url).scheme == "https"
            assert resource.size > 0
            assert re.fullmatch(r"[0-9a-f]{64}", resource.sha256)

    body = b"ACGT\n"
    resource = Resource("https://example.org/file.fa", len(body), hashlib.sha256(body).hexdigest())
    client = MemoryClient(
        {
            resource.url: Route(status=302, headers={"Location": "http://example.org/file.fa"}),
            "http://example.org/file.fa": Route(body=body),
        }
    )
    with pytest.raises(FetchError, match="https"):
        fetch_resource(resource, tmp_path, opts=FetchOpts(open_url=client))
    assert client.requests == [resource.url]


def test_net_04_failed_download_leaves_no_file_and_present_file_skips_request(tmp_path):
    body = b"hello seedmatch"
    good_digest = hashlib.sha256(body).hexdigest()
    resource = Resource("https://example.org/a.bin", len(body), good_digest)

    bad_client = MemoryClient({resource.url: Route(body=b"corrupted bytes")})
    with pytest.raises(FetchError, match="sha256"):
        fetch_resource(resource, tmp_path, opts=FetchOpts(open_url=bad_client))
    assert not (tmp_path / "a.bin").exists()

    good_client = MemoryClient({resource.url: Route(body=body)})
    path = fetch_resource(resource, tmp_path, opts=FetchOpts(open_url=good_client))
    assert path.read_bytes() == body
    assert len(good_client.requests) == 1

    # Second run sees the verified file and makes no network request.
    assert fetch_resource(resource, tmp_path, opts=FetchOpts(open_url=good_client)) == path
    assert len(good_client.requests) == 1


def test_res_01_readers_accept_explicit_paths(tmp_path):
    fasta = tmp_path / "seqs.fa"
    fasta.write_text(">g1\nCTCTATAA\n", encoding="utf-8")
    assert len(read_fasta(fasta)) == 1

    de_path = tmp_path / "de.tsv"
    sirna_de().drop(columns="mer7m8").to_csv(de_path, sep="\t", index=False, na_rep="NA")
    assert len(read_deseq2_table(de_path)) > 0

    mirdb_path = tmp_path / "mirdb.txt"
    shutil.copy(DATA / "mirdb_sample.txt", mirdb_path)
    assert len(read_mirdb(mirdb_path)) > 0

    trrust_path = tmp_path / "trrust.tsv"
    shutil.copy(DATA / "trrust_sample.tsv", trrust_path)
    assert len(read_trrust(trrust_path)) > 0

    string_path = tmp_path / "string.txt"
    shutil.copy(DATA / "string_links_sample.txt", string_path)
    assert len(read_string_links(string_path).links) > 0

    ensdb = tmp_path / "syn.sqlite"
    genome = tmp_path / "syn.2bit"
    shutil.copy(ANNOTATION / "synthetic.sqlite", ensdb)
    shutil.copy(ANNOTATION / "synthetic.2bit", genome)
    with Reference.from_paths(ensdb=ensdb, genome=genome) as ref:
        assert len(ref.sequences(FeatureType.UTR3)) > 0


def test_res_02_core_does_not_search_home_cache_or_cwd(tmp_path, monkeypatch):
    empty_home = tmp_path / "home"
    empty_cache = tmp_path / "cache"
    empty_cwd = tmp_path / "cwd"
    for folder in (empty_home, empty_cache, empty_cwd):
        folder.mkdir()
    monkeypatch.setenv("HOME", str(empty_home))
    monkeypatch.setenv("XDG_CACHE_HOME", str(empty_cache))
    monkeypatch.chdir(empty_cwd)

    with Reference.from_paths(
        ensdb=ANNOTATION / "synthetic.sqlite", genome=ANNOTATION / "synthetic.2bit"
    ) as ref:
        utr3 = ref.sequences(FeatureType.UTR3)
    assert len(utr3) > 0
    assert list(empty_home.iterdir()) == []
    assert list(empty_cache.iterdir()) == []
    assert list(empty_cwd.iterdir()) == []


def test_res_03_from_directory_lists_found_files_in_errors(tmp_path):
    (tmp_path / "notes.txt").write_text("hi", encoding="utf-8")
    (tmp_path / "genome.2bit").write_bytes(b"")
    missing_message = (
        f"{str(tmp_path)!r}: no EnsDb file; expected one file that ends with .sqlite; "
        "the directory has these files: genome.2bit, notes.txt"
    )
    with pytest.raises(InputError, match=exactly(missing_message)):
        Reference.from_directory(tmp_path)

    (tmp_path / "a.sqlite").write_bytes(b"")
    (tmp_path / "b.sqlite").write_bytes(b"")
    dup_message = (
        f"{str(tmp_path)!r}: more than one EnsDb file (a.sqlite, b.sqlite); "
        "expected one file that ends with .sqlite"
    )
    with pytest.raises(InputError, match=exactly(dup_message)):
        Reference.from_directory(tmp_path)


def test_res_04_reference_rejects_mismatched_builds_naming_both_files(tmp_path):
    fasta = tmp_path / "other_build.fa"
    fasta.write_text(">1\nACGT\n", encoding="utf-8")
    (tmp_path / "other_build.fa.fai").write_text("1\t4\t3\t4\t5\n", encoding="utf-8")
    ensdb = ANNOTATION / "synthetic.sqlite"
    with pytest.raises(InputError) as raised:
        Reference.from_paths(ensdb=ensdb, genome=fasta)
    message = str(raised.value)
    assert str(ensdb) in message
    assert str(fasta) in message
    assert "expected the same genome build" in message


def test_res_05_registry_and_cli_list_all_resource_fields(capsys):
    for entry in REGISTRY:
        for resource in entry.resources:
            assert resource.url.startswith("https://")
            assert resource.version
            assert resource.size > 0
            assert re.fullmatch(r"[0-9a-f]{64}", resource.sha256)
            assert resource.license

    assert fetch_cli_main(["list"]) == 0
    out, err = capsys.readouterr()
    assert err == ""
    rows = [line.split("\t") for line in out.splitlines()]
    assert len(rows) == sum(len(entry.resources) for entry in REGISTRY)
    for row in rows:
        assert len(row) == 9
        _group, _key, name, ver, size, sha, url, lic, desc = row
        assert name
        assert ver
        assert int(size) > 0
        assert re.fullmatch(r"[0-9a-f]{64}", sha)
        assert url.startswith("https://")
        assert lic
        assert desc


def test_env_01_works_with_read_only_install_directory(tmp_path):
    pkg_dir = Path(seedmatch.__file__).resolve().parent
    ro_site = tmp_path / "site"
    ro_pkg = ro_site / "seedmatch"
    shutil.copytree(pkg_dir, ro_pkg, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    _chmod_tree(ro_site, stat.S_IRUSR | stat.S_IXUSR, stat.S_IRUSR)
    work = tmp_path / "work"
    work.mkdir()
    try:
        env = os.environ | {
            "PYTHONPATH": str(ro_site),
            "PYTHONDONTWRITEBYTECODE": "1",
        }
        code = textwrap.dedent(
            f"""
            from pathlib import Path
            import seedmatch as sm

            assert Path(sm.__file__).resolve().is_relative_to(Path({str(ro_site)!r}).resolve())
            seqs = sm.SequenceSet.from_records([("g1", "AAAGCTCTATAAAA")])
            counts = sm.count_matches(sm.Guide({GUIDE!r}).target(sm.Seed.MER7M8), seqs)
            print(counts.tolist())
            """
        )
        result = _run_python(code, env=env, cwd=work)
        assert result.returncode == 0, result.stderr
        assert result.stdout.strip() == "[1]"
    finally:
        _chmod_tree(ro_site, stat.S_IRWXU, stat.S_IRUSR | stat.S_IWUSR)


def test_env_02_core_writes_no_files_with_read_only_resources(tmp_path, monkeypatch):
    res_dir = tmp_path / "refs"
    res_dir.mkdir()
    shutil.copy(ANNOTATION / "synthetic.sqlite", res_dir / "synthetic.sqlite")
    shutil.copy(ANNOTATION / "synthetic.2bit", res_dir / "synthetic.2bit")
    shutil.copy(DATA / "Test_seqs.fa", res_dir / "Test_seqs.fa")
    _chmod_tree(res_dir, stat.S_IRUSR | stat.S_IXUSR, stat.S_IRUSR)
    cwd = tmp_path / "work"
    cwd.mkdir()
    monkeypatch.chdir(cwd)
    try:
        with Reference.from_directory(res_dir) as ref:
            utr3 = ref.sequences(FeatureType.UTR3)
        seqs = read_fasta(res_dir / "Test_seqs.fa")
        report = seed_match_report(sirna_de(), seqs, Guide(GUIDE), workers=1)
        assert len(utr3) > 0
        assert len(report.report) > 0
        assert list(cwd.iterdir()) == []
    finally:
        _chmod_tree(res_dir, stat.S_IRWXU, stat.S_IRUSR | stat.S_IWUSR)


def test_env_03_plot_cache_uses_mplconfigdir(tmp_path):
    mpl_dir = tmp_path / "mplcache"
    mpl_dir.mkdir()
    env = os.environ | {"MPLCONFIGDIR": str(mpl_dir)}
    code = textwrap.dedent(
        """
        import io
        import pandas as pd
        from seedmatch.plot import plot_ranges

        fig = plot_ranges(pd.DataFrame({"start": [1, 5], "end": [3, 9]}))
        fig.savefig(io.BytesIO(), format="png")
        """
    )
    result = _run_python(code, env=env)
    assert result.returncode == 0, result.stderr
    assert any(mpl_dir.iterdir())


def test_env_04_unwritable_plot_cache_names_mplconfigdir():
    code = textwrap.dedent(
        """
        import builtins
        import seedmatch

        real_import = builtins.__import__

        def fail_matplotlib(name, *args, **kwargs):
            if name == "matplotlib":
                raise PermissionError(13, "Permission denied", "/ro/mpl")
            return real_import(name, *args, **kwargs)

        builtins.__import__ = fail_matplotlib
        try:
            import seedmatch.plot  # noqa: F401
        except seedmatch.SeedMatchError as error:
            print(str(error))
        """
    )
    result = _run_python(code)
    assert result.returncode == 0, result.stderr
    assert "MPLCONFIGDIR" in result.stdout


def test_env_05_core_bans_runtime_install_and_subprocess():
    banned = tomllib.loads((ROOT / "pyproject.toml").read_text(encoding="utf-8"))["tool"]["ruff"][
        "lint"
    ]["flake8-tidy-imports"]["banned-api"]
    assert "subprocess" in banned
    assert "pip" in banned


def test_env_07_pool_width_obeys_cpu_quota_and_affinity(monkeypatch):
    monkeypatch.setattr(_pool.os, "cpu_count", lambda: 8)
    monkeypatch.setattr(_pool.os, "process_cpu_count", lambda: 3, raising=False)
    assert _pool.pool_width(None) == 3

    monkeypatch.setattr(_pool.os, "cpu_count", lambda: 2)
    monkeypatch.setattr(_pool.os, "process_cpu_count", lambda: 8, raising=False)
    assert _pool.pool_width(None) == 2

    monkeypatch.setattr(_pool.os, "cpu_count", lambda: 8)
    monkeypatch.setattr(_pool.os, "process_cpu_count", None, raising=False)
    monkeypatch.setattr(_pool.os, "sched_getaffinity", lambda _pid: {0, 1, 2}, raising=False)
    assert _pool.pool_width(None) == 3

    # Worker count does not change computed results.
    one = seed_match_report(sirna_de(), sirna_seqs(), Guide(GUIDE), workers=1)
    four = seed_match_report(sirna_de(), sirna_seqs(), Guide(GUIDE), workers=4)
    pd.testing.assert_frame_equal(one.report, four.report)
    pd.testing.assert_frame_equal(one.matches, four.matches)


def test_env_08_does_not_change_thread_limit_variables():
    pinned = dict.fromkeys(THREAD_ENV_VARS, "1")
    env = os.environ | pinned
    code = textwrap.dedent(
        f"""
        import os
        import seedmatch as sm

        seqs = sm.SequenceSet.from_records([("g1", "AAAGCTCTATAAAA")])
        sm.count_matches(sm.Guide({GUIDE!r}).target(sm.Seed.MER7M8), seqs)
        after = {{name: os.environ.get(name) for name in {THREAD_ENV_VARS!r}}}
        print(after)
        """
    )
    result = _run_python(code, env=env)
    assert result.returncode == 0, result.stderr
    assert result.stdout.strip() == repr(pinned)


def test_req_03_hard_limits_reject_values_above_bound():
    seqs = SequenceSet.from_records([("s1", "ACGTACGTACGTACGT")])
    with pytest.raises(InputError, match="expected an integer from 1 to 12"):
        kmer_counts(seqs, k=13)
    with pytest.raises(InputError, match="at most 20000"):
        count_matches("A" * 20001, seqs)
    with pytest.raises(InputError, match="at most 19993"):
        WobbleBulgeOptions(max_bulge=19994)


def test_req_04_match_distances_rows_match_quadratic_formula():
    n = 12
    matches = pd.DataFrame(
        {
            "seq_id": ["s1"] * n,
            "gene_id": ["g1"] * n,
            "start": list(range(1, 10 * n, 10)),
            "end": list(range(7, 10 * n + 6, 10)),
            "width": [7] * n,
        }
    )
    distances = match_distances(matches)
    assert len(distances) == n * (n - 1) // 2


def test_req_05_e_value_null_allocates_before_first_draw(monkeypatch):
    called = False

    def refuse(*_):
        raise MemoryError

    def count_called(*_):
        nonlocal called
        called = True
        return np.zeros(len(sirna_seqs()), dtype=np.int64)

    monkeypatch.setattr(evalue_module, "_result_table", refuse)
    monkeypatch.setattr(evalue_module, "count_matches", count_called)
    with pytest.raises(MemoryError):
        e_value_null(Guide(GUIDE), sirna_seqs(), rng=1, n_random=5)
    assert not called


def test_err_01_all_package_errors_subclass_seedmatch_error():
    package_root = Path(seedmatch.__file__).resolve().parent
    error_classes = set()
    for info in pkgutil.walk_packages([str(package_root)], prefix="seedmatch."):
        if info.name.startswith("seedmatch.search._kernels") or info.name.endswith(".__main__"):
            continue
        module = importlib.import_module(info.name)
        for _name, obj in inspect.getmembers(module, inspect.isclass):
            if obj.__module__ == module.__name__ and issubclass(obj, BaseException):
                error_classes.add(obj)
    # SeedMatchWarning is a Warning (subclass of Exception); all non-Warning errors must subclass
    # SeedMatchError.
    non_warnings = {cls for cls in error_classes if not issubclass(cls, Warning)}
    assert non_warnings == {SeedMatchError, InputError, FetchError}
    for cls in non_warnings:
        assert issubclass(cls, SeedMatchError)


def test_err_02_messages_name_input_bad_value_and_expected_value():
    with pytest.raises(
        InputError, match=exactly("k 20 is out of range; expected an integer from 1 to 12")
    ):
        kmer_counts(sirna_seqs(), k=20)


def test_err_03_enum_errors_list_each_member():
    expected = ", ".join(f"EcdfTest.{member.name}" for member in EcdfTest)
    message = f"test 'ks' is not valid; expected one of {expected}"
    with pytest.raises(InputError, match=exactly(message)):
        ecdf_test(
            sirna_de(), target=["ENSRNOG00000016275"], background=["ENSRNOG00000000127"], test="ks"
        )


def test_err_04_absent_files_raise_file_not_found_with_path(tmp_path):
    missing = tmp_path / "does_not_exist.file"
    for reader in (read_fasta, read_deseq2_table, read_mirdb, read_trrust, read_string_links):
        with pytest.raises(FileNotFoundError, match=re.escape(str(missing))):
            reader(missing)


def test_err_05_checks_run_at_boundary_before_work():
    with pytest.raises(InputError, match="max_mismatch -1 is negative; expected 0 or more"):
        SearchOptions(max_mismatch=-1)
    with pytest.raises(InputError, match="workers 0 is less than 1; expected 1 or more"):
        seed_match_report(sirna_de(), sirna_seqs(), Guide(GUIDE), workers=0)


def test_err_06_silent_wrong_inputs_raise_input_error():
    with pytest.raises(InputError, match="fdr_cutoff nan is not a number"):
        filter_de(sirna_de(), fdr_cutoff=float("nan"))
    with pytest.raises(InputError, match="wobble"):
        ReportOptions(wobble=True, fixed_pattern=True)


def test_err_07_missing_plot_extra_names_the_fix():
    code = textwrap.dedent(
        """
        import sys
        sys.modules["matplotlib"] = None
        import seedmatch.plot  # noqa: F401
        """
    )
    result = _run_python(code)
    assert result.returncode != 0
    assert "install the extra 'plot'" in result.stderr


def test_err_08_error_lists_cap_at_20_with_remaining_count(tmp_path):
    for number in range(1, 26):
        (tmp_path / f"f{number:02d}.sqlite").write_bytes(b"")
    with pytest.raises(InputError) as raised:
        Reference.from_directory(tmp_path)
    message = str(raised.value)
    assert "f20.sqlite, ... and 5 more" in message
    assert "f21.sqlite" not in message

    mirdb_path = tmp_path / "many_species.txt"
    mirdb_path.write_text(
        "\n".join(f"sp{i:02d}-miR-1\tNM_1\t90" for i in range(1, 26)) + "\n", encoding="utf-8"
    )
    with pytest.raises(InputError) as raised:
        read_mirdb(mirdb_path, species="zzz")
    assert "sp20, ... and 5 more" in str(raised.value)
    assert "sp21" not in str(raised.value)


def test_out_01_library_calls_write_nothing_to_streams(capsys):
    de = filter_de(sirna_de())
    seqs = sirna_seqs()
    guide = Guide(GUIDE)
    target = guide.target(Seed.MER7M8)
    annotate_seed_counts(de, seqs, target)
    find_matches(target, seqs)
    seed_match_report(de, seqs, guide, workers=1)
    out, err = capsys.readouterr()
    assert out == ""
    assert err == ""


def test_out_02_warnings_use_seedmatch_warning_and_caller_line():
    network = pd.DataFrame(
        {"source": ["TFA"], "target": ["GA"], "edge_type": ["Repression"], "evidence": ["1"]}
    )
    with pytest.warns(SeedMatchWarning) as caught:
        trrust_scores(network, ["ENSRNOG00000016275"])
    assert len(caught) == 1
    assert Path(caught[0].filename).resolve() == Path(__file__).resolve()


def test_out_03_warnings_emit_once_per_call():
    de = pd.DataFrame({"gene_id": [f"g{i}" for i in range(50)], "log2FoldChange": np.zeros(50)})
    groups = {"a": [f"g{i}" for i in range(30)], "b": [f"g{i}" for i in range(20, 50)]}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        assign_groups(de, groups)
    assert len(caught) == 1
    assert caught[0].category is SeedMatchWarning


def test_out_04_output_size_does_not_grow_with_input(capsys):
    guide = Guide(GUIDE)
    target = guide.target(Seed.MER7M8)
    small = SequenceSet.from_records([(f"s{i}", "CTCTATAA") for i in range(5)])
    large = SequenceSet.from_records([(f"s{i}", "CTCTATAA") for i in range(500)])
    count_matches(target, small)
    small_out = capsys.readouterr()
    count_matches(target, large)
    large_out = capsys.readouterr()
    assert (len(small_out.out.splitlines()), len(small_out.err.splitlines())) == (0, 0)
    assert (len(large_out.out.splitlines()), len(large_out.err.splitlines())) == (0, 0)


def test_out_06_cli_writes_documented_lines_and_stderr_messages(tmp_path, capsys):
    body = b"example"
    resource = Resource(
        "https://example.org/a.txt",
        len(body),
        hashlib.sha256(body).hexdigest(),
        version="1",
        license="MIT",
    )
    entry = Entry(Group.TRRUST, "demo", "demo file", (resource,))
    client = MemoryClient({resource.url: Route(body=body)})
    status = fetch_cli_main(
        ["trrust", "demo", str(tmp_path)], opts=FetchOpts(open_url=client), registry=[entry]
    )
    out, err = capsys.readouterr()
    assert status == 0
    assert out == f"{tmp_path / 'a.txt'}\tdownloaded\n"
    assert err == f"seedmatch-fetch: downloading a.txt ({len(body)} bytes)\n"


def test_doc_01_installed_package_holds_reference_docs():
    pkg = importlib.resources.files("seedmatch")
    for name in ("guide.md", "r-map.md", "divergences.md"):
        text = pkg.joinpath(name).read_text(encoding="utf-8")
        assert len(text) > 100
    guide = pkg.joinpath("guide.md").read_text(encoding="utf-8")
    assert "## Installation, environment, and threads" in guide
    assert "## Requirements and cost" in guide


def test_doc_02_installed_docs_reference_only_installed_files():
    pkg_dir = Path(seedmatch.__file__).resolve().parent
    all_installed = "\n".join(
        [
            *(path.read_text(encoding="utf-8") for path in pkg_dir.rglob("*.md")),
            *(path.read_text(encoding="utf-8") for path in pkg_dir.rglob("*.py")),
        ]
    )
    assert "docs/design.md" not in all_installed
    guide = (pkg_dir / "guide.md").read_text(encoding="utf-8")
    r_map = (pkg_dir / "r-map.md").read_text(encoding="utf-8")
    assert "tests/data/" not in guide
    assert "tests/data/" not in r_map
    divergences = (pkg_dir / "divergences.md").read_text(encoding="utf-8")
    defined_ids = set(re.findall(r"^## (D-\d{3}):", divergences, flags=re.MULTILINE))
    cited_ids = set(re.findall(r"D-\d{3}", all_installed))
    assert cited_ids <= defined_ids


def test_doc_03_each_public_symbol_has_own_docstring():
    missing = []
    for name in seedmatch.__all__:
        obj = getattr(seedmatch, name)
        if inspect.isclass(obj) or inspect.isfunction(obj):
            source = textwrap.dedent(inspect.getsource(obj))
            node = ast.parse(source).body[0]
            if not ast.get_docstring(node):
                missing.append(name)
            if inspect.isclass(obj):
                for member_name, member in obj.__dict__.items():
                    if not member_name.startswith("_") and inspect.isfunction(member):
                        m_node = ast.parse(textwrap.dedent(inspect.getsource(member))).body[0]
                        if not ast.get_docstring(m_node):
                            missing.append(f"{name}.{member_name}")
    assert missing == []


def test_api_01_calls_depend_only_on_explicit_arguments():
    seqs = sirna_seqs()
    guide = Guide(GUIDE)
    target = guide.target(Seed.MER7M8)
    first = count_matches(target, seqs)
    # Run an unrelated search with different options between calls.
    count_matches(
        guide.target(Seed.MER6, wobble=True),
        seqs,
        SearchOptions(max_mismatch=1, fixed_pattern=False),
    )
    second = count_matches(target, seqs)
    np.testing.assert_array_equal(first, second)


def test_api_02_random_functions_require_rng_and_are_reproducible():
    de = sirna_de()
    target = de.loc[de["mer7m8"] >= 1, "gene_id"]
    bg = de.loc[de["mer7m8"] == 0, "gene_id"]
    with pytest.raises(InputError, match="rng"):
        ecdf_test(de, target=target, background=bg, test=EcdfTest.DTS)
    r1 = ecdf_test(de, target=target, background=bg, test=EcdfTest.DTS, rng=42, n_boot=100)
    r2 = ecdf_test(de, target=target, background=bg, test=EcdfTest.DTS, rng=42, n_boot=100)
    assert r1 == r2


def test_api_03_options_are_typed_frozen_dataclasses():
    options_types = (
        SearchOptions,
        FullSearchOptions,
        FullSearchRangesOptions,
        ReportOptions,
        TranscriptFilter,
        WobbleBulgeOptions,
        CompensatoryOptions,
    )
    for cls in options_types:
        assert dataclasses.is_dataclass(cls)
        assert cls.__dataclass_params__.frozen
        assert cls.__annotations__


def test_api_04_compute_is_separate_from_plot_and_plot_writes_no_file(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    de = sirna_de()
    target = de.loc[de["mer7m8"] >= 1, "gene_id"]
    bg = de.loc[de["mer7m8"] == 0, "gene_id"]
    result = ecdf_test(
        de, target=target, background=bg, test=EcdfTest.KS, alternative=Alternative.GREATER
    )
    figure = plot_ecdf(de, {"Background": bg, "mer7m8": target}, result)
    assert len(figure.axes[0].get_lines()) == 2
    assert list(tmp_path.iterdir()) == []
