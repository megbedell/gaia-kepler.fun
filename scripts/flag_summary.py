"""
Summarize the ancillary data product flags in the DR4 one-to-one match tables.

Each row is a flag (or one value of a graded flag / bitmask / status column)
and the columns give the number of targets with that flag and that number as
a fraction of the targets, for all targets and for each ``nasa_planet_status``
group except "none" (only when the catalog has more than one status). Group
fractions are relative to the group size. The exoplanet table has one row per
planet, so it is reduced to one row per Gaia source (host star) first.

Usage:
    python scripts/flag_summary.py [kepler] [k2] [exoplanets]

With no names, all three catalogs are done. For each catalog this reads
``<data-dir>/<name>_dr4_1to1.fits`` and writes

* ``<data-dir>/<name>_dr4_flag_summary.csv`` -- the summary table, which is
  linked from the website at ``<url-base><name>_dr4_flag_summary.csv``;
* ``<include-dir>/<name>_flag_summary.html`` -- a collapsible, tabbed
  Bootstrap table. index.html pulls it into the page with Jekyll
  (``{% include <name>_flag_summary.html %}``) when GitHub Pages builds the
  site; use scripts/preview_site.py to preview it locally.
"""
import argparse
import html
import os
import re

import numpy as np
from astropy.table import Table, unique

CATALOGS = {
    "kepler": {"noun": "<i>Kepler</i> targets", "unique_by": None},
    "k2": {"noun": "<i>K2</i> targets", "unique_by": None},
    "exoplanets": {"noun": "confirmed exoplanet host stars",
                   "unique_by": "source_id"},
}
URL_BASE = "https://users.flatironinstitute.org/~mbedell/gaia-kepler/summary/"

RVS_LABELS = {1: "S/N < 1", 2: "S/N < 3.5", 3: "S/N >= 3.5"}
EPOCH_RVS_LABELS = {1: "very weak", 2: "weak, epoch RVs",
                    3: "moderate/strong, RVs + vbroad"}
NSS_BITS = {1: "astrometric", 2: "spectroscopic", 4: "eclipsing", 8: "resolved"}
GAIA_PLANET_STATUS = ["confirmed", "candidate", "falsepositive", "none"]
NASA_PLANET_STATUS = ["confirmed", "candidate", "falsepositive"]
BOOL_OR_GRADED = ["has_rvs_orbit", "has_rvs", "has_epoch_rvs", "has_epoch_rv",
                  "has_xp", "has_epoch_xp", "has_epoch_photometry",
                  "has_epoch_astrometry", "has_epoch_image",
                  "has_residual_image", "has_mcmc_gspphot", "has_vari"]
GROUP_TITLES = {"all": "All", "confirmed": "Confirmed",
                "candidate": "Candidate", "falsepositive": "False positive"}
# (section key, tab title, intro text) for the HTML tabs
SECTIONS = [
    ("products", "Data products",
     "Gaia DR4 data products available for each source."),
    ("vari", "Variability",
     "Gaia DR4 variability (<code>vari_*</code>) tables containing each source."),
    ("binarity", "Binarity &amp; planets",
     "Non-single-star flags, exoplanet/low-mass companion candidate "
     "probabilities and Gaia DR4 planet status."),
]


def strcol(t, name):
    return np.char.strip(np.asarray(t[name]).astype(str))


def flag_rows(t):
    """Return one dict per summary row: label, mask, section, subrow, tooltip."""
    rows = []

    def add(label, mask, section, subrow=False, tip=None):
        rows.append(dict(label=label, mask=np.asarray(mask), section=section,
                         subrow=subrow, tip=tip))

    for col in BOOL_OR_GRADED:
        v = np.asarray(t[col])
        desc = t[col].description
        if v.dtype == bool:
            add(col, v, "products", tip=desc)
        else:
            labels = RVS_LABELS if col == "has_rvs" else EPOCH_RVS_LABELS
            add(f"{col} > 0", v > 0, "products", tip=desc)
            for k, lab in labels.items():
                add(f"{col} = {k} ({lab})", v == k, "products", True, desc)
        if col == "has_vari":
            add(col, v, "vari", tip=desc)  # repeated as the vari tab header
            sets = [set(s.split(",")) - {""} for s in strcol(t, "vari_tables")]
            for tab in sorted(set().union(*sets)):
                add(f"{tab} vari table", [tab in s for s in sets], "vari", True,
                    f"Source is in vari_{tab}")

    nss = np.asarray(t["non_single_star"])
    desc = t["non_single_star"].description
    add("non_single_star > 0", nss > 0, "binarity", tip=desc)
    for k in range(1, 16):
        if (nss == k).any():
            lab = " + ".join(n for b, n in NSS_BITS.items() if k & b)
            add(f"non_single_star = {k} ({lab})", nss == k, "binarity", True, desc)

    for col in ["exoplanet_candidate_hrd_proba", "lowmass_candidate_hrd_proba"]:
        x = np.ma.filled(np.ma.asarray(t[col]).astype(float), np.nan)
        add(f"{col} > 0.5", x > 0.5, "binarity", tip=t[col].description)

    gps = strcol(t, "gaia_planet_status")
    for s in GAIA_PLANET_STATUS:
        add(f"gaia_planet_status = {s}", gps == s, "binarity",
            tip=t["gaia_planet_status"].description)
    return rows


def summarize(t):
    """Summary table; columns section/subrow/tooltip are for the HTML only."""
    groups = [("all", np.ones(len(t), bool))]
    nps = strcol(t, "nasa_planet_status")
    if len(set(nps)) > 1:
        groups += [(g, nps == g) for g in NASA_PLANET_STATUS if (nps == g).any()]

    rows = flag_rows(t)
    out = Table()
    out["flag"] = [r["label"] for r in rows]
    out["section"] = [r["section"] for r in rows]
    out["subrow"] = [r["subrow"] for r in rows]
    out["tooltip"] = [r["tip"] or "" for r in rows]
    for g, gm in groups:
        n = np.array([(r["mask"] & gm).sum() for r in rows])
        out[f"n_{g}"] = n
        out[f"frac_{g}"] = n / gm.sum()
        out[f"frac_{g}"].format = ".6g"
    out.meta["group_sizes"] = {g: int(gm.sum()) for g, gm in groups}
    return out


def write_csv(summary, outfile):
    # Skip the vari-tab copy of has_vari and the HTML-only columns.
    keep = ~((summary["section"] == "vari") & (summary["flag"] == "has_vari"))
    out = summary[keep]
    out.remove_columns(["section", "subrow", "tooltip"])
    out.meta.clear()
    out.write(outfile, format="ascii.csv", overwrite=True)
    return len(out)


def fmt_pct(n, total):
    if n == 0:
        return "0"
    if n == total:
        return "100"
    pct = 100 * n / total
    if pct >= 99.95:  # don't let a non-complete count round to 100.0
        return f"{pct:.2f}" if pct < 99.995 else f"{pct:.3f}"
    if pct >= 1:
        return f"{pct:.1f}"
    if pct >= 0.1:
        return f"{pct:.2f}"
    return f"{pct:.2g}"


def html_label(flag):
    m = re.fullmatch(r"(\w+) vari table", flag)
    if m:
        return f"<code>vari_{m.group(1)}</code>"
    col, _, rest = flag.partition(" ")
    return f"<code>{col}</code> {html.escape(rest)}".rstrip()


def render_html(summary, name, noun, csv_url):
    groups = list(summary.meta["group_sizes"].items())
    has_status = len(groups) > 1
    pid = f"{name}-flag-summary"
    L = [f'<div class="flag-summary" id="{pid}">',
         '  <p class="mb-4"><b>WHAT\'S AVAILABLE:</b></p>',
         f'  <p class="mb-4">Number of one-to-one matched {noun} with each '
         f'<i>Gaia</i> DR4 data product and flag: '
         f'<a href="{csv_url}">CSV</a></p>',
         f'  <p class="mb-4"><button class="btn btn-primary flag-summary-toggle '
         f'collapsed" type="button" data-toggle="collapse" '
         f'data-target="#{pid}-body" aria-expanded="false" '
         f'aria-controls="{pid}-body"><span class="when-collapsed">Show</span>'
         f'<span class="when-expanded">Hide</span> summary table</button></p>',
         f'  <div class="collapse" id="{pid}-body">',
         '  <ul class="nav nav-tabs justify-content-center" role="tablist">']
    for i, (key, title, _) in enumerate(SECTIONS):
        active = " active" if i == 0 else ""
        L.append(f'    <li class="nav-item"><a class="nav-link{active}" '
                 f'id="{name}-{key}-tab" data-toggle="tab" href="#{name}-{key}" '
                 f'role="tab" aria-controls="{name}-{key}" '
                 f'aria-selected="{"true" if i == 0 else "false"}">{title}</a></li>')
    L += ["  </ul>", '  <div class="tab-content">']
    for i, (key, title, intro) in enumerate(SECTIONS):
        active = " show active" if i == 0 else ""
        L += [f'    <div class="tab-pane fade{active}" id="{name}-{key}" '
              f'role="tabpanel" aria-labelledby="{name}-{key}-tab">',
              f'      <p class="flag-summary-intro">{intro} Hover over a flag '
              f'for its description.</p>',
              '      <div class="table-responsive">',
              '      <table class="table table-sm table-hover'
              f'{"" if has_status else " single-group"}">',
              "        <thead>"]
        if has_status:
            L.append('          <tr><th rowspan="2" class="flag-col">Flag</th>'
                     + "".join(f'<th colspan="2" class="group-col">'
                               f'{GROUP_TITLES[g]}<br><span class="group-size">'
                               f'{size:,}</span></th>' for g, size in groups)
                     + "</tr>")
            L.append("          <tr>" + "".join(
                '<th class="group-col">N</th><th>%</th>' for _ in groups) + "</tr>")
        else:
            size = groups[0][1]
            L.append('          <tr><th class="flag-col">Flag</th>'
                     f'<th class="group-col">N<br><span class="group-size">of '
                     f'{size:,}</span></th><th>%</th></tr>')
        L += ["        </thead>", "        <tbody>"]
        for row in summary[summary["section"] == key]:
            cls = ' class="subrow"' if row["subrow"] else ""
            tip = html.escape(row["tooltip"], quote=True)
            label = (f'<span class="flag-tip" data-toggle="tooltip" '
                     f'data-placement="right" title="{tip}">'
                     f'{html_label(row["flag"])}</span>' if tip
                     else html_label(row["flag"]))
            cells = "".join(f'<td class="group-col">{row[f"n_{g}"]:,}</td>'
                            f'<td>{fmt_pct(row[f"n_{g}"], size)}</td>'
                            for g, size in groups)
            L.append(f'          <tr{cls}><td class="flag-col">{label}</td>'
                     f'{cells}</tr>')
        L += ["        </tbody>", "      </table>", "      </div>", "    </div>"]
    L.append("  </div>")
    if has_status:
        L.append('  <p class="flag-summary-note">Confirmed, candidate and false '
                 'positive are the NASA Exoplanet Archive planet status of each '
                 'target; percentages are relative to the number of targets in '
                 'each column group.</p>')
    L += ["  </div>", "</div>"]
    return "\n".join(L)


def main():
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("names", nargs="*", metavar="name",
                   help=f"catalogs to summarize ({', '.join(CATALOGS)}; default all)")
    p.add_argument("--data-dir", default="data")
    p.add_argument("--include-dir", default="_includes")
    p.add_argument("--url-base", default=URL_BASE,
                   help="URL the CSV files are served from")
    args = p.parse_args()
    bad = set(args.names) - set(CATALOGS)
    if bad:
        p.error(f"unknown catalog(s): {', '.join(sorted(bad))}")

    for name in args.names or CATALOGS:
        cat = CATALOGS[name]
        t = Table.read(os.path.join(args.data_dir, f"{name}_dr4_1to1.fits"))
        if cat["unique_by"]:
            t = unique(t, keys=cat["unique_by"], keep="first")
        summary = summarize(t)
        csv_name = f"{name}_dr4_flag_summary.csv"
        n = write_csv(summary, os.path.join(args.data_dir, csv_name))
        html_path = os.path.join(args.include_dir, f"{name}_flag_summary.html")
        with open(html_path, "w") as f:
            f.write("<!-- Generated by scripts/flag_summary.py; "
                    "do not edit by hand. -->\n")
            f.write(render_html(summary, name, cat["noun"],
                                args.url_base + csv_name) + "\n")
        print(f"{name}: {len(t)} sources, {n} rows -> "
              f"{os.path.join(args.data_dir, csv_name)}, {html_path}")


if __name__ == "__main__":
    main()
