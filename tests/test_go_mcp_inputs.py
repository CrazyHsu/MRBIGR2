"""Input coercion tests for the GO MCP wrapper.

Regression for plot_gsea_results: an inline GSEA result delivered as a JSON
*string* (how this MCP client passes untyped object/array args) must be decoded
via coerce_table, not crash with ``'str' object has no attribute 'copy'``.
"""
from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
SERVER_PY = REPO_ROOT / "tool-mcps" / "go_mcp" / "src" / "server.py"
REPO_SRC = REPO_ROOT / "src"
if str(REPO_SRC) not in sys.path:
    sys.path.insert(0, str(REPO_SRC))


def _load_go_server():
    spec = importlib.util.spec_from_file_location("go_mcp_test_server", SERVER_PY)
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


class FakeMCP:
    def __init__(self) -> None:
        self.tools = {}

    def tool(self):
        def decorate(fn):
            self.tools[fn.__name__] = fn
            return fn

        return decorate


def test_plot_gsea_results_accepts_json_string(tmp_path: Path) -> None:
    server = _load_go_server()
    fake_mcp = FakeMCP()
    server.register(fake_mcp)

    # The inline list arrives as a JSON string at the untyped tool parameter.
    gsea_json = (
        '[{"Term":"t1","NES":2.0,"FDR q-val":0.01,"NOM p-val":0.001},'
        '{"Term":"t2","NES":-1.5,"FDR q-val":0.04,"NOM p-val":0.01}]'
    )

    out = fake_mcp.tools["plot_gsea_results"](
        gsea_json, str(tmp_path / "gsea"), plot_mode="nes_barplot"
    )

    assert isinstance(out, dict)
    assert out  # at least one plot produced
    assert any(Path(p).is_file() for p in out.values())


def test_gene_list_file_paths_are_read_not_split_into_characters(tmp_path: Path) -> None:
    from mrbigr.core import go

    plain = tmp_path / "genes.txt"
    plain.write_text("Zm00001d000001\nZm00001d000002\n\n", encoding="utf-8")
    table = tmp_path / "tested.csv"
    table.write_text("rank,gene_id,p\n1,Zm00001d000003,0.1\n2,Zm00001d000001,0.2\n", encoding="utf-8")
    headerless = tmp_path / "bare.tsv"
    headerless.write_text("Zm00001d000009\t0.5\nZm00001d000008\t0.1\n", encoding="utf-8")

    assert go._coerce_gene_list(str(plain)) == ["Zm00001d000001", "Zm00001d000002"]
    assert go._coerce_gene_list(str(table)) == ["Zm00001d000001", "Zm00001d000003"]
    assert go._coerce_gene_list(str(headerless)) == ["Zm00001d000008", "Zm00001d000009"]
    assert go._coerce_gene_list("g1, g2;g3") == ["g1", "g2", "g3"]


def test_gene_file_header_row_is_not_a_gene(tmp_path: Path) -> None:
    """A GEMMA-style effects table ('trait' column) and an unknown header must not add the header as a gene."""
    from mrbigr.core import go

    effects = tmp_path / "outcomes.effects.csv"
    effects.write_text("trait,chr,rs,ps,beta,p_wald\n"
                       "Zm00001d000001,1,s1,10,0.1,0.5\nZm00001d000002,1,s2,20,0.2,0.4\n"
                       "Zm00001d000001,1,s3,30,0.3,0.3\n", encoding="utf-8")
    unknown = tmp_path / "features.csv"
    unknown.write_text("feature,score\nZm00001d000005,0.1\nZm00001d000004,0.2\n", encoding="utf-8")

    assert go._coerce_gene_list(str(effects)) == ["Zm00001d000001", "Zm00001d000002"]
    assert go._coerce_gene_list(str(unknown)) == ["Zm00001d000004", "Zm00001d000005"]


def test_local_go_enrich_uses_background_file(tmp_path: Path) -> None:
    from mrbigr.core import go

    mapping = tmp_path / "genes2go.txt"
    mapping.write_text("".join(f"g{i}\tGO:0000001\n" for i in range(1, 6))
                       + "".join(f"g{i}\tGO:0000002\n" for i in range(6, 40)), encoding="utf-8")
    background = tmp_path / "background.txt"
    background.write_text("\n".join(f"g{i}" for i in range(1, 40)) + "\n", encoding="utf-8")

    result = go.local_go_enrich(["g1", "g2", "g3", "g4"], str(mapping), pvalue_cutoff=1, qvalue_cutoff=1,
                                background_genes=str(background), drop_unmapped_terms=False,
                                auto_download_obo=False)

    assert not result.empty
    assert int(result["Background_size"].iloc[0]) == 39
