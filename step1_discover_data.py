#!/usr/bin/env python3
"""Discover ENA paired-end Illumina WGS metadata; no sequence downloads."""
import argparse
import csv
import io
import json
import re
import time
import urllib.request
import urllib.parse
from pathlib import Path
from collections import defaultdict

FIELDS = [
    "run_accession", "sample_accession", "secondary_sample_accession",
    "study_accession", "scientific_name", "library_strategy",
    "library_layout", "instrument_platform", "base_count", "fastq_ftp",
    "fastq_bytes", "fastq_md5", "sample_alias", "study_title",
]
ALIASES = {
    "mimulus_guttatus": "Erythranthe guttata",
    "dioscorea_rotundata": "Dioscorea cayenensis subsp. rotundata",
}


def request(endpoint, params):
    url = ("https://www.ebi.ac.uk/ena/" + endpoint + "?"
           + urllib.parse.urlencode(params))
    for attempt in range(4):
        try:
            with urllib.request.urlopen(url, timeout=240) as response:
                return response.read().decode("utf-8-sig")
        except Exception:
            if attempt == 3:
                raise
            time.sleep(10 * (attempt + 1))


def species_key(name):
    key = "_".join(name.replace("_", " ").lower().split())
    if not re.fullmatch(r"[a-z0-9][a-z0-9_.-]*", key):
        raise ValueError(f"Invalid species label: {name!r}")
    return key


def read_species(path):
    # One scientific name per line, or original whitespace-separated slugs.
    species = set()
    for line in path.read_text(encoding="utf-8").splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        words = line.split()
        names = words if all("_" in word for word in words) else [line]
        species.update(species_key(name) for name in names)
    return sorted(species)


def resolve_taxid(name):
    raw = request("taxonomy/rest/scientific-name/" +
                  urllib.parse.quote(name, safe=""), {})
    exact = [t for t in json.loads(raw)
             if t.get("scientificName", "").lower() == name.lower()]
    if len(exact) != 1:
        raise ValueError(f"Taxonomy requires review: {name} ({len(exact)} exact matches)")
    return int(exact[0]["taxId"])


def discover(taxid):
    query = (f'tax_tree({taxid}) AND '
             'library_strategy="WGS" AND '
             'instrument_platform="ILLUMINA" AND '
             'library_layout="PAIRED"')
    data = request("portal/api/search", {
        "result": "read_run", "query": query, "fields": ",".join(FIELDS),
        "format": "tsv", "limit": 0,
    })
    reader = csv.DictReader(io.StringIO(data), delimiter="\t")
    if not set(FIELDS).issubset(reader.fieldnames or []):
        raise ValueError("Invalid ENA response")
    rows = list(reader)
    if any(None in row or any(row[field] is None for field in FIELDS) for row in rows):
        raise ValueError("Malformed ENA row")
    return data, rows


def summarize(species, rows):
    projects = defaultdict(set)
    for row in rows:
        sample = row["secondary_sample_accession"] or row["sample_accession"]
        if sample:
            projects[row["study_accession"]].add(sample)
    return [{"species": species, "project": project, "biosamples": len(samples)}
            for project, samples in projects.items()]


def write_tsv(path, fields, rows):
    tmp = path.with_suffix(".tmp")
    with tmp.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    tmp.replace(path)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--species", type=Path, required=True, help="Species list (one name per line or whitespace-separated underscore labels)")
    parser.add_argument("--synonyms", type=Path, help="Optional headerless TSV: species label, ENA scientific name (overrides built-in aliases)")
    parser.add_argument("--out-dir", type=Path, default=Path("metadata/discovery"))
    args = parser.parse_args(argv)
    aliases = ALIASES.copy()
    try:
        species = read_species(args.species)
        if not species:
            raise ValueError("Empty species list")
        if args.synonyms:
            with args.synonyms.open(encoding="utf-8", newline="") as handle:
                for row in csv.reader(handle, delimiter="\t"):
                    if not row or row[0].startswith("#"):
                        continue
                    if len(row) != 2 or not row[1].strip():
                        raise ValueError("Synonyms require two tab-separated columns")
                    aliases[species_key(row[0])] = row[1].strip().replace("_", " ")
    except (OSError, ValueError) as exc:
        parser.error(str(exc))
    root = args.out_dir
    cache = root / "population_search"
    cache.mkdir(parents=True, exist_ok=True)
    summary, status = [], []
    for sp in species:
        name = aliases.get(sp, sp.replace("_", " "))
        record = dict(species=sp, queried_name=name, taxid="", runs="", projects="", status="failed", error="")
        print("DISCOVERING:", sp, flush=True)
        try:
            taxid = resolve_taxid(name)
            record["taxid"] = taxid
            data, rows = discover(taxid)
            projects = summarize(sp, rows)
            tmp = cache / f"{sp}.tmp"
            tmp.write_text(data, encoding="utf-8")
            tmp.replace(cache / f"{sp}.tsv")
            summary.extend(projects)
            record.update(runs=len(rows), projects=len(projects), status="ok")
            print(sp, "RUNS:", len(rows), "PROJECTS:", len(projects), flush=True)
        except Exception as exc:
            record["error"] = repr(exc)
            print("FAILED:", sp, repr(exc), flush=True)
        status.append(record)
        time.sleep(1)
    write_tsv(root / "discovered_projects.tsv", ["species", "project", "biosamples"],
              sorted(summary, key=lambda r: (r["species"], -r["biosamples"])))
    write_tsv(root / "discovery_status.tsv", ["species", "queried_name", "taxid", "runs", "projects", "status", "error"], status)
    failed = sum(r["status"] != "ok" for r in status)
    print(f"DISCOVERY COMPLETE: {len(species)-failed}/{len(species)} successful", flush=True)
    return int(failed > 0)


if __name__ == "__main__":
    raise SystemExit(main())
