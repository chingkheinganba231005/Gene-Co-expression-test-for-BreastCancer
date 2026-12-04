"""Fetch verified reference metadata from PubMed (by DOI) into refs.json.

Every reference in the manuscript comes from here: nothing is typed by hand.
Usage: python tools/fetch_refs.py   (needs network; ~1 request per second)
"""
import json, time, urllib.parse, urllib.request, xml.etree.ElementTree as ET
from pathlib import Path

DOIS = {
    # clinical context
    "cortazar2014": "10.1016/S0140-6736(13)62422-8", "vonminckwitz2019": "10.1056/NEJMoa1814017",
    "prat2020": "10.1016/S1470-2045(20)30450-2", "prat2022": "10.1016/j.ebiom.2021.103801",
    "sparano2018": "10.1056/NEJMoa1804710", "cardoso2016": "10.1056/NEJMoa1602253",
    # prior prediction work
    "hatzis2011": "10.1001/jama.2011.593", "ignatiadis2012": "10.1200/JCO.2011.39.5624",
    "desmedt2008": "10.1158/1078-0432.CCR-07-4756", "denkert2018": "10.1016/S1470-2045(17)30904-X",
    "sammut2022": "10.1038/s41586-021-04278-5", "cantore2026": "10.1016/j.annonc.2026.05.700",
    "zhang2026": "10.3389/fonc.2026.1781380", "omar2023": "10.1186/s12967-023-04713-3",
    "fekete2019": "10.1002/ijc.32369", "venet2011": "10.1371/journal.pcbi.1002240",
    # methods and reporting
    "simon2009": "10.1093/jnci/djp335", "mcshane2013": "10.1038/nature12564",
    "collins2024": "10.1136/bmj-2023-078378", "nosek2018": "10.1073/pnas.1708274114",
    "leek2010": "10.1038/nrg2825", "johnson2007": "10.1093/biostatistics/kxj037",
    "paquet2015": "10.1093/jnci/dju357", "foroutan2018": "10.1186/s12859-018-2435-4",
    "nielsen2010": "10.1158/1078-0432.CCR-10-1282", "ayers2017": "10.1172/JCI91190",
    "parker2009": "10.1200/JCO.2008.18.1370", "langfelder2008": "10.1186/1471-2105-9-559",
    "liberzon2015": "10.1016/j.cels.2015.12.004", "dersimonian1986": "10.1016/0197-2456(86)90046-2",
    "debray2015": "10.1016/j.jclinepi.2014.06.018", "vancalster2019": "10.1186/s12916-019-1466-7",
    "riley2021": "10.1002/sim.9025", "riley2016": "10.1136/bmj.i3140",
    "barrett2013": "10.1093/nar/gks1193", "geiss2008": "10.1038/nbt1385",
    # cohorts (original publications of the GEO series)
    "sota2025": "10.1007/s12282-025-01687-6", "zoeller2021": "10.1371/journal.pone.0251163",
    "ignatiadis2019": "10.1093/jnci/djy076", "schneeweiss2013": "10.1093/annonc/mdt182",
    "wolf2022": "10.1016/j.ccell.2022.05.005", "loibl2018": "10.1016/S1470-2045(18)30111-6",
    "horak2013": "10.1158/1078-0432.CCR-12-1359", "shi2010": "10.1038/nbt.1665",
    "tabchy2010": "10.1158/1078-0432.CCR-10-1265", "iwamoto2011": "10.1093/jnci/djq524",
    "desmedt2011": "10.1200/JCO.2010.31.2231", "miyake2012": "10.1111/j.1349-7006.2012.02231.x",
    "deronde2013b": "10.1007/s10549-012-2340-x", "prat2014": "10.1158/1078-0432.CCR-13-0239",
    "guarneri2015": "10.1634/theoncologist.2015-0138", "park2020": "10.1038/s41467-020-19933-0",
    "chen2022": "10.3389/fimmu.2022.948601", "hoogstraat2022": "10.1038/s41523-022-00428-8",
    "jensen2023": "10.1038/s41523-023-00551-0", "derouane2024": "10.1186/s13058-024-01788-8",
    "li2024": "10.1172/JCI176454", "guevaranieto2025": "10.1186/s10020-025-01338-8",
    "deronde2013a": "10.1093/nar/gkt845", "shen2012": "10.1186/1755-8794-5-51",
    "farmer2009": "10.1038/nm.1908",
}
E = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"


def get(url):
    for attempt in range(5):
        try:
            time.sleep(0.6)
            with urllib.request.urlopen(url, timeout=30) as r:
                return r.read()
        except Exception as e:  # rate limit: back off
            time.sleep(3 * (attempt + 1))
    raise RuntimeError(url)


def record(doi):
    ids = json.loads(get(E + "esearch.fcgi?db=pubmed&retmode=json&term=" + urllib.parse.quote(doi + "[doi]")))
    ids = ids["esearchresult"]["idlist"]
    if len(ids) != 1:
        return {"doi": doi, "error": f"{len(ids)} PubMed hits"}
    a = ET.fromstring(get(E + f"efetch.fcgi?db=pubmed&retmode=xml&id={ids[0]}")).find(".//Article")
    authors = []
    for au in a.findall("AuthorList/Author"):
        if au.find("LastName") is not None:
            authors.append([au.findtext("LastName"), au.findtext("Initials") or ""])
        elif au.find("CollectiveName") is not None:
            authors.append([au.findtext("CollectiveName"), ""])
    year = a.findtext("Journal/JournalIssue/PubDate/Year") or (a.findtext("Journal/JournalIssue/PubDate/MedlineDate") or "")[:4]
    title = "".join(a.find("ArticleTitle").itertext()).strip()
    return {"pmid": ids[0], "doi": doi, "authors": authors, "title": title,
            "journal": a.findtext("Journal/ISOAbbreviation"), "volume": a.findtext("Journal/JournalIssue/Volume") or "",
            "pages": a.findtext("Pagination/MedlinePgn") or (a.findtext("ELocationID[@EIdType='pii']") or ""),
            "year": year}


if __name__ == "__main__":
    out = Path(__file__).resolve().parents[1] / "refs.json"
    refs = json.loads(out.read_text()) if out.exists() else {}
    for k, d in DOIS.items():
        if k in refs and "error" not in refs[k]:
            continue
        refs[k] = record(d)
        r = refs[k]
        print(k, r.get("error") or f'{r["authors"][0][0]} {r["year"]} {r["journal"]} {r["volume"]}:{r["pages"]} | {r["title"][:70]}', flush=True)
    out.write_text(json.dumps(refs, indent=1, ensure_ascii=False))
