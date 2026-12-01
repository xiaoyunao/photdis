"""Direct production contrasts on the frozen advisor caches. Run on allocated NERSC CPU."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path

import numpy as np

from photdis.stage1 import require_compute
from photdis_advisor_statistics import (
    M_NAMES, P_NAMES, REF_NAMES, block_draws, chosen_refs, ess, field_tables,
    interval, phase_group,
)
from photdis_advisor_models import receipt_read
from photdis_advisor_roster import CONFIG, PROTOCOL
from photdis_closeout_common import FROZEN, RESULT, csv_rows, read, save_json, sha, verified_input
from unified_sample_training_pool import CHANNELS

BASELINE = "931c6413c4460c2bc060eccd9bf2b174af5c9ac3"
ROSTER_HASH = "01c81411e11db2f7e7dc7972a527cf6ee49e2a6a7731295f0175837185b0d4ea"
COMPLETE_HASH = "12dd266161154634df050a16d4574074c98c4cb875b6c3a00bb28983df094ee4"
PROD = "production_C"
FIELDS = ("development_fields", "fixed_review_fields")
MODELS = ("C", "CM", "W-C", "W-C1")
# Each tuple fixes the required support and the direction (baseline, candidate).
CONTEXTS = {
    "direct_CM": ((PROD, "CM"), [(PROD, "CM")]),
    "direct_W1": ((PROD, "W-C1"), [(PROD, "W-C1")]),
    "Q12_three": (("C", "W-C", "W-C1"), [("C", "W-C"), ("W-C", "W-C1"), ("C", "W-C1")]),
    "Q12_four": ((PROD, "C", "W-C", "W-C1"), [(PROD, "C"), ("C", "W-C"), ("W-C", "W-C1"), (PROD, "W-C1")]),
    "Q12_five": ((PROD, "C", "CM", "W-C", "W-C1"), [(PROD, "CM"), (PROD, "W-C1"), ("CM", "W-C1")]),
    "route_C_reference": (("C", "R_C"), [("C", "R_C")]),
    "route_C_production": ((PROD, "R_C"), [(PROD, "R_C")]),
    "route_production": ((PROD, "R_prod"), [(PROD, "R_prod")]),
}


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def document(path):
    return json.loads(path.read_text())


def csv_read(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def checked(path, expected):
    return verified_input(path, BASELINE, expected)


def match_indices(ids, query):
    order = np.argsort(ids)
    idx = np.searchsorted(ids[order], query)
    assert (idx < len(order)).all() and len(order) == len(np.unique(ids))
    rows = order[idx]
    np.testing.assert_array_equal(ids[rows], query)
    return rows


def cached_product(path, roster, receipt, name, binding):
    stamp = document(path.with_suffix(".json"))
    assert stamp["model_sha256"] == receipt["model_sha256"]
    assert stamp["model"] == name and stamp["role"] == path.parent.name
    assert stamp["roster_sha256"] == binding["sha256"]
    z = read(checked(path, stamp["sha256"]), ("ls_id", "TYPE", "supported", "asked"))
    for key in ("ls_id", "TYPE"):
        np.testing.assert_array_equal(z[key], roster[key])
    asked = roster["q12"] if name.startswith("W-") else np.ones(len(z["ls_id"]), bool)
    np.testing.assert_array_equal(z["asked"], asked)
    assert not np.any(z["supported"] & ~asked)
    assert int(z["supported"].sum()) == stamp["supported"]
    return z["supported"], stamp["sha256"]


def production_support(role, p, roster_doc):
    if role == "coverage":
        source = RESULT / "coverage/probability_sample.csv"
        index = {r["partition"]: r for r in csv_read(checked(source, roster_doc["source_coverage"]))}
        supported = np.zeros(len(p["ls_id"]), bool)
        for part in np.unique(p["partition"]):
            i = np.flatnonzero(p["partition"] == part)
            stamp_path = FROZEN / "production/production" / part / "complete.json"
            row = index[part]
            stamp = document(checked(stamp_path, row["production_receipt"]))
            assert stamp["binding"]["model"] == roster_doc["published_model"]
            state_path = stamp_path.with_name("states.npz")
            z = read(checked(state_path, stamp["outputs"]["states.npz"]), ("ls_id", "TYPE", "state"))
            j = match_indices(z["ls_id"], p["ls_id"][i])
            np.testing.assert_array_equal(z["TYPE"][j], p["TYPE"][i])
            np.testing.assert_array_equal(np.bincount(z["state"], minlength=3), stamp["states"])
            np.testing.assert_allclose(p["coverage_weight"][i], float(row["weight"]))
            supported[i] = z["state"][j] > 0
        return supported
    if role == FIELDS[0]:
        stamp = document(FROZEN / "model/freeze.json")
        model = stamp["selected"]
        cand = stamp["candidates"][model]
        assert cand["model_sha256"] == roster_doc["published_model"]
        path = FROZEN / "model" / f"{model}_development.npz"
        z = read(checked(path, cand["development_pdf_sha256"]), ("ls_id", "TYPE"))
        ids = z["ls_id"]
    else:
        stamp = document(FROZEN / "validation/complete.json")
        path = FROZEN / "validation/same_star_distances.npz"
        z = read(checked(path, stamp["outputs"][path.name]), ("ls_id", "TYPE", "supported_rows"))
        ids = z["ls_id"][z["supported_rows"]]
    assert (z["TYPE"] == b"PSF").all() and len(np.unique(ids)) == len(ids)
    return np.isin(p["ls_id"], ids)


def load_role(root, role, model_docs, roster_doc):
    p, binding = receipt_read(root, role)
    n = len(p["ls_id"])
    assert digest(p["identity"]) == binding["identity_sha256"]
    assert n == len(np.unique(p["ls_id"])) and (p["common_observed_r"] < 21).all()
    assert np.isfinite(p["common_observed_r"]).all()
    w = p["coverage_weight"] if role == "coverage" else p["weight"]
    assert (np.isfinite(w) & (w > 0)).all()
    hashes, metrics = {}, {}
    for name in (*MODELS, PROD):
        if name == PROD:
            support = production_support(role, p, roster_doc)
        else:
            path = root / "predictions" / role / f"{name}.npz"
            support, key = cached_product(path, p, model_docs[name], name, binding)
            hashes[str(path.relative_to(root))] = key
        metrics[name] = dict(supported=support)
        if role == "coverage":
            continue
        path = root / "scores" / role / f"{name}.npz"
        stamp = document(path.with_suffix(".json"))
        z = read(checked(path, stamp["sha256"]))
        hashes[str(path.relative_to(root))] = stamp["sha256"]
        np.testing.assert_array_equal(z["ls_id"], p["ls_id"])
        np.testing.assert_array_equal(np.isfinite(z["shells"]).all(axis=1), support)
        assert stamp["numeric_rows"] == int(support.sum())
        metrics[name].update(score={k:z[k] for k in ("chosen", *REF_NAMES)}, parallax=z["parallax"])
    selected = p["q12"] & metrics["W-C1"]["supported"]
    for route, fallback in (("R_C", "C"), ("R_prod", PROD)):
        a, b = metrics[fallback], metrics["W-C1"]
        m = dict(supported=np.where(selected, b["supported"], a["supported"]))
        if role != "coverage":
            m["score"] = {k:np.where(selected[:, None], b["score"][k], a["score"][k]) for k in a["score"]}
            m["parallax"] = np.where(selected[:, None], b["parallax"], a["parallax"])
        metrics[route] = m
    if role != FIELDS[0]:
        path = root / "statistics" / role / "routed_candidate.npz"
        z = read(path, ("ls_id", "TYPE", "model_version", "support_status"))
        hashes[str(path.relative_to(root))] = sha(path)
        np.testing.assert_array_equal(z["ls_id"], p["ls_id"])
        np.testing.assert_array_equal(z["TYPE"], p["TYPE"])
        np.testing.assert_array_equal(z["model_version"], np.where(selected, "W-C1", "C"))
        np.testing.assert_array_equal(z["support_status"], metrics["R_C"]["supported"])
    return p, metrics, selected, hashes


def membership(p, metrics, refs):
    cells = np.column_stack((p["chosen"], p["north"], phase_group(p), np.digitize(p["common_observed_r"], [18, 20])))
    domains = {}
    for ctx, (models, pairs) in CONTEXTS.items():
        requested = p["q12"].copy() if "W-C1" in models else np.ones(len(cells), bool)
        common = requested & np.logical_and.reduce([metrics[k]["supported"] for k in models])
        valid = {}
        for channel, ref in refs.items():
            valid[channel] = common & np.isfinite(ref).all(axis=1) & (ref[:, 1] > 0)
            for model in models:
                cols = metrics[model]["score"][channel]
                np.testing.assert_array_equal(common & np.isfinite(cols[:, 0]), valid[channel])
                assert np.isfinite(cols[valid[channel]]).all()
        ids = p["ls_id"]
        counts = []
        for cell, n in zip(*np.unique(cells[valid["chosen"]], axis=0, return_counts=True)):
            if n >= PROTOCOL["minimum_common_per_global_cell"]:
                counts.append(dict(cell=cell.tolist(), n=int(n)))
        domains[ctx] = dict(requested=requested, common=common, chosen=valid["chosen"],
                            record=dict(models=models, pairs=pairs, requested_n=int(requested.sum()),
                                        common_pdf_n=int(common.sum()), common_pdf_ids=digest(ids[common]),
                                        reference_ids={k:digest(ids[v]) for k,v in valid.items()},
                                        chosen_n=int(valid["chosen"].sum()), admitted_cells=counts))
    return domains


def deletion_audit(p, a, b, used, mask):
    # Independent block sums also check every retained cell and the published paired interval.
    sky, ix, draws = block_draws(p["sky_block"])
    cell = np.column_stack((p["chosen"], p["north"], phase_group(p), np.digitize(p["common_observed_r"], [18, 20])))
    d = b["score"]["chosen"][:,0] - a["score"]["chosen"][:,0]
    w = p["weight"].astype(float)
    loo, bt = [], []
    for row in used:
        keep = mask & (cell == row["cell"]).all(axis=1)
        assert keep.sum() == row["n"]
        weights = np.bincount(ix[keep], w[keep], minlength=len(sky))
        gains = np.bincount(ix[keep], w[keep]*d[keep], minlength=len(sky))
        with np.errstate(invalid="ignore", divide="ignore"):
            loo.append((gains.sum()-gains)/(weights.sum()-weights))
            bt.append((draws@gains)/(draws@weights))
    return sky, np.mean(loo, axis=0), np.mean(bt, axis=0)


def coverage(p, m, wise):
    w = p["coverage_weight"].astype(float)
    rows = []
    rbin = np.digitize(p["common_observed_r"], [18,20])
    for side in ("all","north","south"):
        hemi = np.ones(len(w), bool) if side == "all" else p["north"] == (side == "north")
        for j, mag in enumerate(("all", *M_NAMES)):
            parent = hemi if j == 0 else hemi & (rbin == j-1)
            for route, fallback in (("R_C","C"), ("R_prod",PROD)):
                support = m[route]["supported"]
                masks = {"Q12_quality":p["q12"], "W1_channel":wise, "supported_fallback":~wise & support,
                         "no_pdf":~support, "fallback_requested":~wise, "production_supported":m[PROD]["supported"],
                         "new_support_vs_production":support & ~m[PROD]["supported"],
                         "lost_support_vs_production":~support & m[PROD]["supported"]}
                np.testing.assert_array_equal(wise.astype(int) + (~wise & support) + ~support, 1)
                for key, mask in masks.items():
                    selected = parent & mask
                    rows.append(dict(hemisphere=side,magnitude=mag,route=route,fallback=fallback,channel=key,
                                     parent_n=int(parent.sum()),n=int(selected.sum()),parent_weight=w[parent].sum(),
                                     weight=w[selected].sum(),fraction=w[selected].sum()/w[parent].sum(),
                                     parent_ess=ess(w[parent]),partitions=len(np.unique(p["partition"][parent]))))
    return rows


def route_identity_counts(p, m, selected):
    fallback = ~selected
    a, b = m["R_C"]["supported"], m["R_prod"]["supported"]
    groups = {"W1_in_both_routes":selected, "both_request_fallback":fallback,
              "both_fallbacks_supported":fallback & a & b, "C_fallback_only":fallback & a & ~b,
              "production_fallback_only":fallback & ~a & b, "both_no_pdf":~a & ~b}
    counts = {key:dict(n=int(mask.sum()), ls_id_sha256=digest(p["ls_id"][mask])) for key,mask in groups.items()}
    assert counts["both_request_fallback"]["n"] == sum(counts[k]["n"] for k in
           ("both_fallbacks_supported","C_fallback_only","production_fallback_only","both_no_pdf"))
    return counts


def support_row(p, m, base, cand, domain):
    requested, common = domain["requested"], domain["common"]
    a, b = m[base]["supported"], m[cand]["supported"]
    masks = {"requested":requested, "base_pdf":a, "candidate_pdf":b, "both_pdf":a & b,
             "added_pdf":~a & b, "lost_pdf":a & ~b, "neither_pdf":~a & ~b,
             "context_common_pdf":common, "valid_chosen":domain["chosen"]}
    return {name:int((requested & keep).sum()) for name, keep in masks.items()}


def role_summary(role, p, m, refs, domains, old_route, saved):
    panels = [(a,b,domains[ctx]["common"],ctx) for ctx, (_,pairs) in CONTEXTS.items() for a,b in pairs]
    detail, cells, decisions = field_tables(p, refs, m, panels, include_cross=False,
                                            requested_masks={k:v["requested"] for k,v in domains.items()})
    for row in (*detail, *cells):
        row["role"] = role
    saved["global_cells"].extend(cells)
    for row in detail:
        target = "routing_comparisons" if row["selection"].startswith("route_") else "direct_comparisons"
        saved[target].append(row)
    prior_gains = {}
    role_decisions = []
    for (base,cand,_,ctx), result in zip(panels, decisions):
        assert result["selection"] == ctx and result["contrast"] == f"{cand}-{base}"
        dom = domains[ctx]
        used = dom["record"]["admitted_cells"]
        crows = [r for r in cells if r["selection"] == ctx and r["base"] == base and r["candidate"] == cand and r["global_cell"]]
        actual = {(CHANNELS.index(r["reference"]), int(r["hemisphere"]=="north"), P_NAMES.index(r["population"]),
                   M_NAMES.index(r["magnitude"])):r["common_n"] for r in crows}
        assert actual == {tuple(r["cell"]):r["n"] for r in used}
        relevant = {r["domain"]:r for r in detail if r["reference"]=="chosen" and r["selection"]==ctx and
                    r["base"]==base and r["candidate"]==cand}
        all_row = relevant["all"]
        assert all_row["common_n"] == dom["record"]["chosen_n"]
        sky, loo, boot = deletion_audit(p, m[base], m[cand], used, dom["chosen"])
        live = np.isin(sky, p["sky_block"][dom["chosen"]])
        assert live.sum() == result["global_blocks"]
        assert np.isfinite(boot).sum() == result["global_valid_bootstrap"]
        assert (~np.isfinite(loo[live])).sum() == result["global_undefined_deletion"]
        np.testing.assert_allclose(interval(boot), [result["global_low95"],result["global_high95"]], atol=1e-12)
        np.testing.assert_allclose([np.nanmin(loo[live]),np.nanmax(loo[live])],
                                   [result["global_delete_min"],result["global_delete_max"]], atol=1e-12)
        for label, val in zip(sky[live], loo[live]):
            saved["delete_one_block"].append(dict(role=role,selection=ctx,base=base,candidate=cand,sky_block=int(label),
                                                  global_gain=val if np.isfinite(val) else None))
        totals = support_row(p, m, base, cand, dom)
        focus = {}
        for name in ("ordinary_dwarf","faint_20_21"):
            row = relevant[name]
            focus[name] = {key:row[key] for key in ("common_n","blocks","gain","gain_low95","gain_high95","tail_change",
                                                     "tail_change_high95","abs_bias_worsening")}
            focus[name]["passed"] = result["distance_guards"][name]
        summary = dict(role=role,base=base,candidate=cand,**totals,**result,object_weighted_gain=all_row["gain"],
                       object_weighted_low95=all_row["gain_low95"],object_weighted_high95=all_row["gain_high95"],
                       object_weighted_n=all_row["common_n"],focus=focus)
        role_decisions.append(summary)
        prior_gains[ctx,base,cand] = result["global_gain"]
        if role == FIELDS[1] and ctx == "route_C_reference":
            assert all_row["common_n"] == int(old_route["chosen_comparison_n"]) == 64173
            np.testing.assert_allclose(all_row["gain"], float(old_route["chosen_gain"]), rtol=0, atol=1e-12)
    chains = {"Q12_three":["C","W-C","W-C1"], "Q12_four":[PROD,"C","W-C","W-C1"],
              "Q12_five":[PROD,"CM","W-C1"]}
    for ctx, chain in chains.items():
        ok = domains[ctx]["chosen"]
        scores = [m[name]["score"]["chosen"][ok,0] for name in chain]
        residue = np.sum(np.diff(scores, axis=0),axis=0) - (scores[-1]-scores[0])
        np.testing.assert_allclose(residue, 0., atol=1e-10)
        delta = sum(prior_gains[ctx,a,b] for a,b in zip(chain,chain[1:])) - prior_gains[ctx,chain[0],chain[-1]]
        np.testing.assert_allclose(delta, 0., atol=1e-12)
        saved["closure"].append(dict(role=role,selection=ctx,common_n=int(ok.sum()),source_max_abs=float(np.max(abs(residue))),
                                     global_difference=delta))
    return role_decisions


def run(root, dest):
    require_compute()
    dest.mkdir(parents=True, exist_ok=True)
    roster = document(checked(root/"roster/roster_receipt.json", ROSTER_HASH))
    complete = document(checked(root/"complete.json", COMPLETE_HASH))
    freeze = document(checked(root/"review_freeze.json", complete["review_freeze"]))
    assert sha(CONFIG) == freeze["protocol"] == complete["protocol"]
    assert len(freeze["models"]) == 19 and freeze["q12_preferred"] == "W-C1" and not freeze["enable_q1_only"]
    models = {k:document(checked(root/"models"/f"{k}.json", freeze["model_receipts"][k])) for k in MODELS}
    protocol = dict(baseline=BASELINE, scope_sha256="17bc6a69cb1e9a56fee74f90519ebf7a0c5c7f218986a30c9b3d4b95325ea48c",
                    evaluation="post-hoc production contrasts on previously opened evaluation identities",
                    fits_total=19,new_fits=0,new_predictions=0,new_application_mc=0,whole_catalog_runs=0,
                    route="Both routes select W-C1 exactly on q12 & W-C1.supported. Otherwise R_C uses C, R_prod uses production_C.",
                    model_versions={PROD:roster["published_model"],**{k:v["model_sha256"] for k,v in models.items()}},
                    minimum_cell_n=32,cell_axes=PROTOCOL["global_cell"],cell_codes=dict(reference=list(CHANNELS),
                    hemisphere=["south","north"],population=P_NAMES,magnitude=M_NAMES), bootstrap=PROTOCOL["block_bootstrap"],
                    guards=PROTOCOL["distance_guards"],statistical_gate="lower95>0 and for >=10 blocks every deletion finite and >0",
                    reference_offsets=roster["reference_offsets"],chosen_priority=PROTOCOL["chosen_priority"],
                    input_receipts=dict(roster=ROSTER_HASH,complete=COMPLETE_HASH,freeze=complete["review_freeze"]),roles={})
    loaded, routing_identities = {}, {}
    for role in (*FIELDS, "coverage"):
        print("Checking frozen inputs", role, flush=True)
        p, metrics, wise, hashes = load_role(root, role, models, roster)
        routing_identities[role] = route_identity_counts(p, metrics, wise)
        info = dict(roster=roster["roles"][role],cache_hashes=hashes,w1_selected_n=int(wise.sum()),
                    w1_selected_ls_id_sha256=digest(p["ls_id"][wise]),production_support_ids=digest(p["ls_id"][metrics[PROD]["supported"]]))
        if role in FIELDS:
            refs = chosen_refs(p, roster["reference_offsets"])
            domains = membership(p, metrics, refs)
            info.update(contexts={k:v["record"] for k,v in domains.items()},weight_sha256=digest(p["weight"]),
                        sky_block_sha256=digest(p["sky_block"]))
            loaded[role] = p, metrics, refs, domains
        else:
            loaded[role] = p, metrics, wise
            info.update(weight_sha256=digest(p["coverage_weight"]),production_partitions=len(np.unique(p["partition"])))
        protocol["roles"][role] = info
    target = dest/"comparison_protocol.json"
    if target.exists():
        assert document(target) == json.loads(json.dumps(protocol))
    else:
        save_json(target, protocol)
    print("Protocol frozen", sha(target), flush=True)
    tables = {k:[] for k in ("direct_comparisons","global_cells","routing_comparisons","delete_one_block","closure")}
    cov = coverage(*loaded["coverage"])
    tables["coverage"] = cov
    entire = {r["channel"]:r["fraction"] for r in cov if r["route"]=="R_prod" and r["hemisphere"]==r["magnitude"]=="all"}
    np.testing.assert_allclose(entire["W1_channel"], .4557746345685536, atol=1e-12, rtol=0)
    assert round(100*entire["Q12_quality"],2)==47.02
    old_file = "statistics/fixed_review_fields/routing_summary.csv"
    old_route = csv_read(checked(root/old_file, complete["outputs"][old_file]))[-1]
    review = {}
    for role in FIELDS:
        print("Comparing cached scores", role, flush=True)
        review[role] = role_summary(role, *loaded[role], old_route, tables)
    index = {role:{(r["selection"],r["contrast"]):r for r in rows} for role,rows in review.items()}
    concordance = []
    for key, fixed in index[FIELDS[1]].items():
        dev = index[FIELDS[0]][key]
        concordance.append(dict(selection=key[0],contrast=key[1],development_pass=dev["passed"],fixed_pass=fixed["passed"],
                                both_pass=dev["passed"] and fixed["passed"],same_gain_sign=np.sign(dev["global_gain"])==np.sign(fixed["global_gain"])))
    tables["global_scores"] = [{k:v for k,v in r.items() if k not in ("focus","distance_guards")} |
                                {f"{k}_pass":v for k,v in r["distance_guards"].items()} for rows in review.values() for r in rows]
    for filename, rows in tables.items():
        csv_rows(dest/f"{filename}.csv", rows)
    adoptable = {item["selection"]:item["both_pass"] for item in concordance
                 if item["selection"] in ("direct_CM","direct_W1","route_C_production","route_production")}
    save_json(dest/"decision.json",dict(protocol=sha(target),by_role=review,development_fixed=concordance,
              routing_identities=routing_identities, eligible_on_both_roles=adoptable,
              preferred_WISE_route="R_prod" if adoptable["route_production"] else None,
              WISE_rationale="Preserves all supported production fallback identities by construction.",
              CM_scope="common observed r<21, production and CM supported; magnitude-conditioned candidate",
              W1_scope="common observed r<21, Q12, production and W-C1 supported; infrared candidate",
              coverage=entire,original_route_replay=old_route,
              K4="CM-C equal-cell gains near zero after paired training perturbations. All four intervals include zero. "
                 "Cluster improvements persist in 16/16 system-realizations. WISE did not undergo K4.",
              author_decision="Author selects catalogue version after reviewing both roles and applicability.",
              job=os.environ.get("SLURM_JOB_ID"),output_sha256={k:sha(dest/f"{k}.csv") for k in tables}))
    print("Comparison complete", flush=True)


if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.cache, args.output)
