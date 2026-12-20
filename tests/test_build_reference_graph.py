import csv
import importlib.util
import json
import logging
from pathlib import Path

from utils.graph import PhylogeneticGraph
from utils.graph_reconstruction import audit_reference
from utils.provenance import ExperimentRun


ROOT = Path(__file__).resolve().parents[1]
SPEC = importlib.util.spec_from_file_location("build_reference_graph", ROOT / "src/06_build_reference_graph.py")
build = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(build)


def test_export_partial_graph_and_repeat_run(tmp_path):
    settings = dict(yfull_dir=tmp_path, mitoleaf_dir=tmp_path, rcrs_fasta=tmp_path / "rCRS.fna",
                    output_dir=tmp_path / "runs", provenance_checksums=True)
    settings["output_dir"].mkdir()
    settings["rcrs_fasta"].write_text(">NC_012920.1\n" + "A" * 16569 + "\n", encoding="utf-8")
    (tmp_path / "current_mtree.json").write_text(json.dumps({
        "id": "L", "snps": "!A3G",
        "children": [{"id": "H2a2a1", "snps": "G1A"},
                     {"id": "L*", "children": []}, {"id": "X1'3", "snps": "G1A!"}],
    }), encoding="utf-8")
    (tmp_path / "tree.json").write_text(json.dumps({
        "name": "mt-MRCA", "HG": "1G 2M 3.1c",
        "children": [{"name": "H2a2a1", "HG": "A1"}, {"name": "X1'3", "HG": "A1"}],
    }), encoding="utf-8")
    for _ in range(2):
        with ExperimentRun("build", tmp_path, tmp_path / "provenance") as experiment:
            assert build.run(settings, logging.getLogger("test_build"), experiment) == 1
        manifest = json.loads(experiment.manifest_path.read_text(encoding="utf-8"))
        assert manifest["metrics"]["outcome"] == "partial"
        assert manifest["status"] == "success"
    first, second = sorted(settings["output_dir"].iterdir())
    for path in first.rglob("*"):
        if path.is_file() and path.name != "summary.json":
            assert path.read_bytes() == (second / path.relative_to(first)).read_bytes()
    summary = json.loads((first / "summary.json").read_text(encoding="utf-8"))
    assert summary["graphs"]["YFull"]["mutation_paths"]["paths"]["service"] == 1
    roots = json.loads((first / "root_reconstruction.json").read_text(encoding="utf-8"))
    assert roots["YFull"]["roundtrip"]
    assert roots["mitoLEAF"]["state"]["overrides"][1]["alleles"] == ["A", "C"]
    exported = json.loads((first / "mitoLEAF/graph.json").read_text(encoding="utf-8"))
    assert exported["graph"]["normalized_root_events"][2]["raw"] == "3.1c"
    assert exported["edges"][0]["attributes"]["mutations"] == ["A1"]
    assert exported["edges"][0]["attributes"]["normalized_events"][0]["before"]["alleles"] == ["G"]
    with (first / "haplogroup_mapping.tsv").open(encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream, delimiter="\t"))
    assert any(row["name_key"] == "x1'3" for row in rows)
    reimported = PhylogeneticGraph.from_newick(first / "YFull/tree.nwk")
    assert set(attr["name"] for _, attr in reimported.nodes(data=True)) == {"L", "L*", "H2a2a1", "X1'3"}

    graph = PhylogeneticGraph.from_mitoleaf(tmp_path / "tree.json")
    audit_reference(graph, "AAA")
    assert graph.to_graphml(tmp_path / "graph.graphml").is_file()
    assert all(path.is_file() for path in graph.to_tsv(tmp_path / "graph_tsv").values())


def test_missing_references_produce_failed_summary(tmp_path):
    settings = dict(yfull_dir=tmp_path, mitoleaf_dir=tmp_path, rcrs_fasta=tmp_path / "rCRS.fna",
                    output_dir=tmp_path / "runs", provenance_checksums=False)
    settings["output_dir"].mkdir()
    settings["rcrs_fasta"].write_text(">NC_012920.1\n" + "A" * 16569 + "\n", encoding="utf-8")
    with ExperimentRun("build", tmp_path, tmp_path / "provenance") as experiment:
        assert build.run(settings, logging.getLogger("test_build"), experiment) == 2
    summary_path, = settings["output_dir"].glob("*/summary.json")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    assert summary["outcome"] == "failed"
    assert summary["comparison"]["status"] == "not_checked"
    assert all(report["error"]["type"] == "FileNotFoundError" for report in summary["graphs"].values())
