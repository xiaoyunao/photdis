"""Verify the advisor science products with no manuscript tooling."""

import argparse
from importlib.metadata import version
import json
from pathlib import Path

import numpy as np

from photdis.stage1 import hash_ids, require_compute
from photdis_advisor_models import STRESS, receipt_read, settings
from photdis_advisor_roster import CONFIG
from photdis_closeout_common import read, save_json, sha, verified_input


def run(output):
    final=output/"complete.json"
    record=json.loads(final.read_text())
    freeze_path=verified_input(output/"review_freeze.json",final,record["review_freeze"])
    freeze=json.loads(freeze_path.read_text())
    assert freeze["protocol"]==record["protocol"]==sha(CONFIG)
    verified_input(output/"runtime.json",final,record["runtime"])
    verified_input(output/"decision.json",freeze_path,freeze["dev_gate"])
    assert len(freeze["models"])==len(set(freeze["models"]))<=19
    tables={path:sha(verified_input(output/path,final,digest)) for path,digest in record["outputs"].items()}
    training,_=receipt_read(output,"training")
    audits=[]
    n_pdf=0
    for role in ("fixed_review_fields","fixed_review_clusters"):
        p,binding=receipt_read(output,role)
        assert not np.intersect1d(training["identity"],p["identity"]).size
        prefix=output/"predictions"/role
        role_shape=len(p["ls_id"])
        for name in freeze["models"]:
            marker=prefix/f"{name}.json"
            pred=json.loads(marker.read_text())
            model_path=verified_input(output/"models"/f"{name}.json",freeze_path,freeze["model_receipts"][name])
            model=json.loads(model_path.read_text())
            assert pred["model_sha256"]==model["model_sha256"] and pred["roster_sha256"]==binding["sha256"]
            assert marker.stat().st_mtime>=freeze_path.stat().st_mtime
            path=verified_input(prefix/f"{name}.npz",marker,pred["sha256"])
            z=read(path)
            np.testing.assert_array_equal(z["ls_id"],p["ls_id"])
            np.testing.assert_array_equal(z["TYPE"],p["TYPE"])
            assert z["ls_id"].dtype==np.dtype("int64") and (z["TYPE"]==b"PSF").all()
            assert len(z["asked"])==len(z["supported"])==role_shape
            assert np.all(~z["supported"] | z["asked"])
            _, sample, stress = settings(name)
            if stress:
                key=tuple(read(prefix/f"{other}.npz",("supported",))["supported"] for other in ("C","M","CM"))
                np.testing.assert_array_equal(z["asked"],np.logical_and.reduce(key))
                assert name in STRESS
            else:
                expected=np.ones(role_shape,bool) if sample=="all" else p[sample]
                np.testing.assert_array_equal(z["asked"],expected)
                np.testing.assert_array_equal(z["row"],np.flatnonzero(z["supported"]))
            rows=z["row"]
            assert len(rows)==len(np.unique(rows))
            assert z["asked"][rows].all() and len(rows)==pred["numeric_pdfs"]
            n_pdf+=len(rows)
            for offset in range(0,len(rows),1024):
                s=slice(offset,offset+1024)
                m=z["mass"][s]
                e=z["mu_edges"][s]
                q=z["mu"][s]
                assert np.all(m>=0) and np.isfinite(m).all()
                np.testing.assert_allclose(m.sum(axis=1,dtype="f8"),1.,rtol=0,atol=1e-7)
                np.testing.assert_allclose(np.diff(e,axis=1),.1,rtol=0,atol=1e-10)
                assert np.all(np.diff(q,axis=1)>=0) and np.isfinite(q).all()
                assert np.all(q[:,0]>=e[:,0]-1e-10) and np.all(q[:,-1]<=e[:,-1]+1e-10)
            sampled=np.argsort(hash_ids(p["ls_id"][rows]+20261201))[:16]
            audit_n=0
            for k in sampled:
                # Inverse CDF, distinct implementation, evaluated only at the
                # fitted quantiles. Float32 bin masses dominate residuals.
                c=np.r_[0.,np.cumsum(z["mass"][k],dtype="f8")]
                c=c/c[-1]
                np.testing.assert_allclose(np.interp(z["mu"][k],z["mu_edges"][k],c),
                                           [.025,.16,.5,.84,.975],rtol=0,atol=2e-7)
                audit_n+=1
            audits.append(dict(role=role,arm=name,requested=int(z["asked"].sum()),
                               supported=int(z["supported"].sum()),pdf=len(rows),quantile_checks=audit_n))
    plot_record=output/"figures/figure_receipt.json"
    figure_source=json.loads(plot_record.read_text())["output"]
    assert 1<=sum(name.endswith(".pdf") for name in figure_source)<=2
    for name,digest in figure_source.items():
        verified_input(plot_record.parent/name,plot_record,digest)
    save_json(output/"scientific_verification.json",dict(complete=sha(final),reference_identities_verified=True,
              scopes=audits,validated_pdf_rows=n_pdf,science_tables=len(tables),
              figure_receipt=sha(plot_record),figure_files=len(figure_source),numpy=version("numpy")))
    print(f"Verified {len(audits)} aligned role/model tables, {n_pdf:,} PDF rows, {len(tables)} score receipts",flush=True)


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output",type=Path)
    args=cli.parse_args()
    require_compute()
    run(args.output)
