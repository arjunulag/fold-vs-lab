"""Download the four public inputs into data/ (about 2.5 MB total). Skips files already there."""
import pathlib
import urllib.request

DATA = pathlib.Path(__file__).parent / "data"
FILES = {
    # Findlay et al. 2018 BRCA1 saturation genome editing scores (CC0, MaveDB)
    "sge.csv": "https://api.mavedb.org/api/v1/score-sets/urn:mavedb:00000097-0-2/scores",
    # BRCA1 coding sequence, RefSeq NM_007294.3 (the transcript the SGE scores use)
    "cds.fa": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
              "?db=nuccore&id=NM_007294.3&rettype=fasta_cds_na&retmode=text",
    # AlphaFold DB predicted structure for BRCA1 (UniProt P38398)
    "AF-P38398-F1-model_v6.pdb": "https://alphafold.ebi.ac.uk/files/AF-P38398-F1-model_v6.pdb",
    # AlphaMissense scores for every possible BRCA1 missense change
    "AF-P38398-F1-aa-substitutions.csv":
        "https://alphafold.ebi.ac.uk/files/AF-P38398-F1-aa-substitutions.csv",
}


def main():
    DATA.mkdir(exist_ok=True)
    for name, url in FILES.items():
        path = DATA / name
        if path.exists() and path.stat().st_size > 1000:
            print(f"have {name}")
            continue
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=60) as r:
            path.write_bytes(r.read())
        print(f"got  {name} ({path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
