"""Annotated manuscripts (oktopy.manuscripts): licences, JATS parsing, sentences, placing claims."""
import shutil
import subprocess
from pathlib import Path

import pytest

from oktopy import manuscripts as m

JATS = """<article xmlns:xlink="http://www.w3.org/1999/xlink"><front><journal-meta><journal-title>J Test</journal-title>
</journal-meta><article-meta><article-id pub-id-type="doi">10.1/x</article-id><title-group><article-title>A test</article-title>
</title-group><contrib-group><contrib contrib-type="author"><name><surname>Smith</surname><given-names>A</given-names></name>
</contrib></contrib-group><pub-date><year>2024</year></pub-date><permissions><license xlink:href="https://creativecommons.org/licenses/by/4.0/">
<license-p>CC BY 4.0.</license-p></license></permissions><abstract><p>SPP1 macrophages expand in fibrotic lungs. Nothing else.</p>
</abstract></article-meta></front><body><sec><title>Results</title><p>We found that SPP1+ macrophages expand in IPF lungs
<xref ref-type="bibr" rid="b1">[1]</xref> (Fig. 2A). AT1 cells were lost, e.g. in the lower lobes. MERTK and SPP1 rise in macrophages.</p>
<fig id="f1"><label>Fig. 1</label><caption><p>AT2 cells decrease in IPF.</p></caption></fig></sec></body></article>"""


def test_licences():
    assert m.licence_allows("cc by") and m.licence_allows("CC BY-NC") and m.licence_allows("cc0")
    assert not m.licence_allows("cc by-nc-nd") and not m.licence_allows("") and not m.licence_allows(None)


def test_sentences_keep_abbreviations():
    s = m.sentences("AT1 cells were lost (Fig. 2A), e.g. in lobes. Then et al. said so. Next one.")
    assert s == ["AT1 cells were lost (Fig. 2A), e.g. in lobes.", "Then et al. said so.", "Next one."]


def test_parse_and_place(tmp_path):
    f = tmp_path / "p.xml"
    f.write_text(JATS)
    j = m.parse_jats(f)
    assert j["title"] == "A test" and j["authors"] == ["A Smith"] and j["year"] == "2024" and "creativecommons" in j["licence_url"]
    text = " ".join(s for b in j["blocks"] if b["k"] != "h" for s in b["s"])
    assert "[1]" not in text and "(Fig. 2A)" in text  # citations dropped, figure references kept
    assert any(b["k"] == "fig" and b["lab"] == "Fig. 1" for b in j["blocks"])
    claims = [{"id": "C1", "quote": "SPP1+ macrophages expand in IPF lungs", "location": "Results", "genes": ["SPP1", "MERTK"],
               "cell_types": ["Macrophages"]},
              {"id": "C2", "quote": "AT2 cells decrease in IPF", "location": "Fig. 1", "genes": [], "cell_types": ["AT2"]},
              {"id": "C3", "quote": "a sentence that is not in this paper at all", "location": "Results", "genes": [],
               "cell_types": []}]
    main, related, unplaced = m.place(j["blocks"], claims)
    b, s = main["C1"][0]
    assert j["blocks"][b]["sec"] == "Results" and "SPP1+ macrophages" in j["blocks"][b]["s"][s]
    assert j["blocks"][main["C2"][0][0]]["k"] == "fig"
    assert unplaced == ["C3"]
    assert any("MERTK" in j["blocks"][b]["s"][s] for b, s in related["C1"])  # two of the claim's genes


def test_render_escapes_script_end(tmp_path):
    doc = {"paper": "p", "meta": {"first_author": "A", "year": "2024"}, "mode": "notes", "claims": {},
           "title": "x</script><script>alert(1)</script>", "atlas": "../atlas.html"}
    page = m.render(doc)
    assert "</script><script>alert" not in page


def test_pages_run_in_node(tmp_path):
    """Full-text, notes and index pages run (node, on the CI runners; skipped where node is missing)."""
    node = shutil.which("node")
    if not node:
        pytest.skip("node not installed")
    f = tmp_path / "p.xml"
    f.write_text(JATS)
    j = m.parse_jats(f)
    claim = {"id": "p-C1", "statement": "SPP1 macrophages expand", "quote": "SPP1+ macrophages expand in IPF lungs",
             "location": "Results", "verdict": "Supported", "certainty": "High", "centrality": "headline",
             "cell_types": ["Macrophages"], "genes": ["SPP1", "MERTK"], "reasons": "", "statements": [],
             "tests": [{"d": "a", "role": "replication", "o": "reproduced", "sp": "human"},
                       {"d": "b", "role": "other_species", "o": "not_reproduced", "sp": "mouse", "con": "bleo"}],
             "groups": {"species": [{"g": "human", "k": 2, "call": "holds"}]}}
    main, related, unplaced = m.place(j["blocks"], [claim])
    base = {"paper": "p", "meta": {"first_author": "Smith", "year": "2024", "doi": "10.1/x"}, "atlas": "../atlas.html",
            "claims": {"p-C1": claim}, "licence": "cc by", "pmcid": "PMC1", "generated": "2026-12-11", "field": "Test"}
    docs = [{**base, "mode": "full", "blocks": j["blocks"], "authors": j["authors"], "journal": "J", "year": "2024",
             "licence_text": "CC BY", "licence_url": "https://creativecommons.org/licenses/by/4.0/", "title": "A test",
             "main": main, "related": related, "unplaced": unplaced},
            {**base, "mode": "notes", "title": "A test", "authors": [], "journal": "J", "year": "2024", "reason": "x"},
            {"mode": "index", "papers": [{"paper": "p", "mode": "full", "claims": 1, "placed": 1, "meta": base["meta"],
                                          "verdicts": ["Supported"], "title": "A test"}],
             "atlas": "../atlas.html", "field": "Test", "meta": {}, "paper": "", "claims": {}}]
    smoke = Path(__file__).parent / "manuscript_smoke.js"
    for i, d in enumerate(docs):
        page = tmp_path / f"{i}.html"
        page.write_text(m.render(d))
        r = subprocess.run([node, str(smoke), str(page)], capture_output=True, text=True)
        assert r.returncode == 0 and r.stdout.startswith("ok"), r.stderr[-3000:]
