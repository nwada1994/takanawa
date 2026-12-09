"""The packing of the LGPL sources of an executable folder (scripts/dev/lgpl_sources.py), on a synthetic
conda environment: a package with a recipe whose source is a local file (file:// URL), so that nothing is
downloaded from the internet."""
import hashlib
import io
import json
import sys
import tarfile
import zipfile
from pathlib import Path

import pytest

pytest.importorskip("yaml")
pytest.importorskip("compression.zstd")    # a .conda package holds .tar.zst files (Python 3.14)

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "scripts/dev"))
import lgpl_sources  # noqa: E402

SOURCE = b"the source of a library\n" * 100
SOURCE_SHA = hashlib.sha256(SOURCE).hexdigest()


def tar_zst(members):
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w:zst") as archive:
        for name, data in members.items():
            info = tarfile.TarInfo(name)
            info.size = len(data)
            archive.addfile(info, io.BytesIO(data))
    return buffer.getvalue()


def meta_yaml(source_url, sha256=SOURCE_SHA, patch="patches/0001-fix.patch"):
    return ("package:\n  name: libgcc\n  version: 1.2.3\nsource:\n"
            "  - url:\n      - %s\n    sha256: %s\n    patches:\n      - %s\n"
            "extra:\n  remote_url: https://github.com/conda-forge/example-feedstock\n  sha: abc123\n"
            % (source_url, sha256, patch))


def make_package(tmp_path, name="libgcc-1.2.3-h0_1", yaml_text=None, recipe_files=None):
    source = tmp_path / "upstream" / "gcc-1.2.3.tar.gz"
    source.parent.mkdir(exist_ok=True)
    source.write_bytes(SOURCE)
    info = {"info/recipe/meta.yaml": (yaml_text or meta_yaml(source.as_uri())).encode(),
            "info/recipe/parent/patches/0001-fix.patch": b"--- a\n+++ b\n",
            "info/about.json": b"{}", "info/index.json": b"{}"}
    info.update(recipe_files or {})
    path = tmp_path / "packages" / (name + ".conda")
    path.parent.mkdir(exist_ok=True)
    with zipfile.ZipFile(path, "w") as bundle:
        bundle.writestr("metadata.json", '{"conda_pkg_format_version": 2}')
        bundle.writestr("info-%s.tar.zst" % name, tar_zst(info))
        bundle.writestr("pkg-%s.tar.zst" % name, tar_zst({"lib/libquadmath.so.0.0.0": b"\0"}))
    return path


def make_record(package, name="libgcc", files=("lib/libquadmath.so.0.0.0", "lib/libquadmath.so.0"),
                license_="GPL-3.0-only WITH GCC-exception-3.1", **fields):
    record = {"name": name, "version": "1.2.3", "build": "h0_1", "license": license_, "files": list(files),
              "fn": package.name, "url": package.as_uri(), "sha256": hashlib.sha256(package.read_bytes()).hexdigest()}
    record.update(fields)
    return record


def make_environment(tmp_path, *records):
    prefix = tmp_path / "env"
    (prefix / "conda-meta").mkdir(parents=True)
    for record in records:
        (prefix / "conda-meta" / ("%s-%s-%s.json" % (record["name"], record["version"], record["build"]))
         ).write_text(json.dumps(record), encoding="utf-8")
    return prefix


def make_folder(tmp_path, names=("libquadmath.so.0.0.0",), links=("libquadmath.so.0",)):
    folder = tmp_path / "bin" / "takanawa_linux_x86_64"
    (folder / "_internal").mkdir(parents=True)
    (folder / "takanawa").write_bytes(b"\0")
    (folder / "_internal" / "libother.so.1").write_bytes(b"\0")
    for name in names:
        (folder / "_internal" / name).write_bytes(b"\0")
    for link in links:
        try:
            (folder / "_internal" / link).symlink_to(names[0])
        except OSError:      # no right to make links (Windows): a file of the same name does as well here
            (folder / "_internal" / link).write_bytes(b"\0")
    return folder


def run(tmp_path, folder, prefix, expect=None):
    output = tmp_path / "out" / "lgpl.tar.gz"
    result = lgpl_sources.main([str(folder), "--prefix", str(prefix), "--platform", "linux_x86_64",
                                "--version", "0.1.0", "--output", str(output), "--work", str(tmp_path / "work")]
                               + (["--expect", expect] if expect else []))
    return result, output


def test_the_source_of_the_package_that_owns_the_library_is_packed(tmp_path):
    package = make_package(tmp_path)
    prefix = make_environment(tmp_path, make_record(package), make_record(package, name="python", files=["bin/python"]))
    folder = make_folder(tmp_path)
    result, output = run(tmp_path, folder, prefix, expect="libgcc")
    assert result == 0
    with tarfile.open(output) as archive:
        names = archive.getnames()
        root = "takanawa-0.1.0-linux_x86_64-lgpl-sources"
        assert root + "/libgcc-1.2.3-h0_1/sources/gcc-1.2.3.tar.gz" in names
        assert root + "/libgcc-1.2.3-h0_1/conda-recipe/meta.yaml" in names
        assert root + "/libgcc-1.2.3-h0_1/conda-recipe/parent/patches/0001-fix.patch" in names
        assert archive.extractfile(root + "/libgcc-1.2.3-h0_1/sources/gcc-1.2.3.tar.gz").read() == SOURCE
        readme = archive.extractfile(root + "/README.txt").read().decode()
    assert "libgcc" in readme and "1.2.3" in readme and SOURCE_SHA in readme
    assert "_internal/libquadmath.so.0.0.0 (libquadmath)" in readme
    assert "_internal/libquadmath.so.0 (libquadmath)" in readme       # the link is listed too
    assert "patches/0001-fix.patch" in readme and "example-feedstock at commit abc123" in readme


def test_a_folder_without_lgpl_parts_writes_nothing(tmp_path):
    package = make_package(tmp_path)
    prefix = make_environment(tmp_path, make_record(package))
    folder = make_folder(tmp_path, names=("libother.so.2",), links=())
    result, output = run(tmp_path, folder, prefix, expect="none")
    assert result == 0 and not output.exists()


def test_the_packages_found_must_be_the_ones_that_the_notice_names(tmp_path, capsys):
    package = make_package(tmp_path)
    prefix = make_environment(tmp_path, make_record(package))
    folder = make_folder(tmp_path)
    assert run(tmp_path, folder, prefix, expect="none")[0] == 1
    assert "NOTICE.txt" in capsys.readouterr().err
    assert run(tmp_path, folder, prefix, expect="libgcc,libiconv")[0] == 1


def test_a_library_that_two_packages_list_has_no_single_owner(tmp_path, capsys):
    package = make_package(tmp_path)
    prefix = make_environment(tmp_path, make_record(package), make_record(package, name="libgcc-ng"))
    result, _ = run(tmp_path, make_folder(tmp_path), prefix)
    assert result == 1 and "not owned by exactly" in capsys.readouterr().err


def test_a_library_that_no_package_lists_is_an_error(tmp_path, capsys):
    package = make_package(tmp_path)
    prefix = make_environment(tmp_path, make_record(package, files=["lib/libgcc_s.so.1"]))
    result, output = run(tmp_path, make_folder(tmp_path), prefix)
    assert result == 1 and not output.exists() and "owners are none" in capsys.readouterr().err


def test_a_source_with_another_sha256_is_not_shipped(tmp_path, capsys):
    package = make_package(tmp_path, yaml_text=meta_yaml((tmp_path / "upstream" / "gcc-1.2.3.tar.gz").as_uri(),
                                                         sha256="0" * 64))
    prefix = make_environment(tmp_path, make_record(package))
    result, output = run(tmp_path, make_folder(tmp_path), prefix)
    error = capsys.readouterr().err
    assert result == 1 and not output.exists()
    assert "no URL gives gcc-1.2.3.tar.gz" in error and SOURCE_SHA in error


def test_a_patch_that_the_package_lacks_is_an_error(tmp_path, capsys):
    package = make_package(tmp_path, yaml_text=meta_yaml((tmp_path / "upstream" / "gcc-1.2.3.tar.gz").as_uri(),
                                                         patch="patches/missing.patch"))
    prefix = make_environment(tmp_path, make_record(package))
    result, _ = run(tmp_path, make_folder(tmp_path), prefix)
    assert result == 1 and "patches/missing.patch" in capsys.readouterr().err


def test_a_package_file_that_is_not_the_installed_one_is_an_error(tmp_path, capsys):
    package = make_package(tmp_path)
    prefix = make_environment(tmp_path, make_record(package, sha256="1" * 64))
    result, _ = run(tmp_path, make_folder(tmp_path), prefix)
    assert result == 1 and "conda-meta says" in capsys.readouterr().err


def test_a_package_without_a_recipe_is_an_error(tmp_path, capsys):
    package = make_package(tmp_path, recipe_files={"info/recipe/meta.yaml": b"package:\n  name: x\n"})
    prefix = make_environment(tmp_path, make_record(package))
    result, _ = run(tmp_path, make_folder(tmp_path), prefix)
    assert result == 1 and "no source" in capsys.readouterr().err


def test_a_source_without_a_sha256_is_an_error(tmp_path, capsys):
    text = "package:\n  name: x\nsource:\n  url: https://example.org/x.tar.gz\n"
    package = make_package(tmp_path, yaml_text=text)
    prefix = make_environment(tmp_path, make_record(package))
    result, _ = run(tmp_path, make_folder(tmp_path), prefix)
    assert result == 1 and "not a URL with a sha256" in capsys.readouterr().err


def test_another_package_that_states_lgpl_needs_a_decision(tmp_path, capsys):
    package = make_package(tmp_path)
    other = make_record(package, name="libglib", files=["lib/libglib-2.0.so.0"], license_="LGPL-2.1-or-later")
    prefix = make_environment(tmp_path, make_record(package), other)
    folder = make_folder(tmp_path)
    (folder / "_internal" / "libglib-2.0.so.0").write_bytes(b"\0")
    result, _ = run(tmp_path, folder, prefix)
    assert result == 1 and "libglib" in capsys.readouterr().err


def test_a_package_that_states_lgpl_for_parts_that_are_not_in_the_folder_is_passed(tmp_path):
    package = make_package(tmp_path)
    cctbx = make_record(package, name="cctbx-base", files=["lib/libcctbx.so"], license_="BSD-3-Clause, LGPL-2.1")
    prefix = make_environment(tmp_path, make_record(package), cctbx)
    folder = make_folder(tmp_path)
    (folder / "_internal" / "libcctbx.so").write_bytes(b"\0")
    assert run(tmp_path, folder, prefix, expect="libgcc")[0] == 0


def test_a_package_file_missing_from_the_cache_is_fetched_by_its_url(tmp_path):
    package = make_package(tmp_path)
    record = make_record(package, package_tarball_full_path=str(tmp_path / "gone" / "libgcc.tar.bz2"))
    prefix = make_environment(tmp_path, record)
    assert run(tmp_path, make_folder(tmp_path), prefix)[0] == 0
    assert (tmp_path / "work" / "packages" / package.name).is_file()


def test_the_urls_tried_for_a_source():
    urls = lgpl_sources.candidate_urls(["http://ftp.gnu.org/pub/gnu/libiconv/libiconv-1.18.tar.gz"])
    assert urls == ["http://ftp.gnu.org/pub/gnu/libiconv/libiconv-1.18.tar.gz",
                    "https://ftp.gnu.org/pub/gnu/libiconv/libiconv-1.18.tar.gz",
                    "https://ftpmirror.gnu.org/libiconv/libiconv-1.18.tar.gz"]
    assert lgpl_sources.candidate_urls(["https://example.org/a.tar.gz"]) == ["https://example.org/a.tar.gz"]


def test_the_names_of_the_lgpl_files():
    names = {part: pattern for part, pattern, _, _ in lgpl_sources.LGPL_PARTS}
    for name in ("libquadmath.so.0.0.0", "libquadmath.0.dylib", "libquadmath.dylib"):
        assert names["libquadmath"].search(name)
    for name in ("iconv.dll", "charset.dll", "libiconv.so.2", "libcharset.1.dylib"):
        assert names["libiconv"].search(name)
    for name in ("charset_normalizer.so", "libquadmath_extra.so", "libiconvx.so", "md.cpython-314.so"):
        assert not names["libiconv"].search(name) and not names["libquadmath"].search(name)
