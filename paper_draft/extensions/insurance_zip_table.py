"""Flatten the California Department of Insurance SB 824 wildfire risk report to one CSV row per record.

    python insurance_zip_table.py --xlsx Residential-Property-Coverage-Amounts-Wildfire-Risk-and-Losses.xlsx \
        --out sb824_zip.csv [--county ALAMEDA]

The workbook (insurance.ca.gov, "Residential Property Coverage Amounts, Wildfire Risk, and Losses") shows a pivot
table; the records behind it sit in the pivot cache: source, calendar year, policy type, ZIP code, average coverage
A and C, average protection class, average insurer fire risk score, policy counts by insurer risk tier (negligible,
low, moderate, high, extreme), earned premium and exposure, and non-catastrophe and catastrophe fire and smoke
losses and claim counts, with the county.
"""
import argparse
import csv
import zipfile
import xml.etree.ElementTree as ET

NS = "{http://schemas.openxmlformats.org/spreadsheetml/2006/main}"


def value(el):
    tag = el.tag[len(NS):]
    if tag == "m":
        return None
    return el.get("v")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--xlsx", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--county", default=None)
    args = p.parse_args()
    with zipfile.ZipFile(args.xlsx) as z:
        definition = ET.fromstring(z.read("xl/pivotCache/pivotCacheDefinition1.xml"))
        fields, shared = [], []
        for cf in definition.iter(NS + "cacheField"):
            fields.append(cf.get("name").strip())
            items = cf.find(NS + "sharedItems")
            shared.append([value(e) for e in items] if items is not None and len(items) else None)
        county_col = fields.index("County")
        with z.open("xl/pivotCache/pivotCacheRecords1.xml") as f, open(args.out, "w", newline="", encoding="utf-8") as o:
            w = csv.writer(o)
            w.writerow(fields)
            kept = total = 0
            for _, el in ET.iterparse(f):
                if el.tag != NS + "r":
                    continue
                row = []
                for i, c in enumerate(el):
                    if c.tag == NS + "x":
                        row.append(shared[i][int(c.get("v"))])
                    else:
                        row.append(value(c))
                el.clear()
                total += 1
                if args.county and (row[county_col] or "").strip().upper() != args.county.upper():
                    continue
                w.writerow(row)
                kept += 1
    print(f"[OK] {kept} of {total} records -> {args.out}")


if __name__ == "__main__":
    main()
