"""Apply the verified Photdis closeout measurements to the supplied Final v1 source."""
import argparse
import csv
import json
from pathlib import Path
import re
import shutil

import numpy as np


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def replace(source, old, new):
    if source.count(old)!=1:
        raise ValueError(f"Expected a unique source paragraph or label: {old[:95]}")
    return source.replace(old,new,1)


def caption(tex,label,new):
    end=tex.index(r"\label{"+label+"}")
    start=tex.rfind(r"\caption{",0,end)
    if start<0 or not tex[start:end].rstrip().endswith("}"):
        raise ValueError(label)
    return tex[:start]+r"\caption{"+new+"}\n"+tex[end:]


def interval(row,scale=100):
    return f"{scale*float(row['estimate']):.2f}",f"{scale*float(row['lower95']):.2f}",f"{scale*float(row['upper95']):.2f}"


def main(original, target, figures, analysis):
    if target.exists():
        raise FileExistsError(target)
    shutil.copytree(original,target,ignore=shutil.ignore_patterns("manuscript.pdf","manuscript.log","manuscript.blg",
        "manuscript.bbl","AUTHOR_REVIEW_zh.txt","BUILD_RECORD.json","EVIDENCE_MANIFEST.json","figures","figure_data","evidence"))
    (target/"figures").mkdir()
    (target/"figure_data").mkdir()
    for path in sorted(figures.glob("Fig*")):
        folder="figures" if path.suffix==".pdf" else "figure_data"
        if path.suffix in (".pdf",".csv",".npz"):
            shutil.copy2(path,target/folder/path.name)
    shutil.copytree(analysis,target/"evidence",ignore=shutil.ignore_patterns("*.log","raw","inputs"))
    shutil.copytree(original/"evidence",target/"evidence/final_v1")
    shutil.copy2(original/"EVIDENCE_MANIFEST.json",target/"evidence/final_v1/ORIGINAL_EVIDENCE_MANIFEST.json")

    def revise(filename, edit):
        p=target/filename
        p.write_text(edit(p.read_text()))

    summary=rows(analysis/"population/responses.csv")
    main_method="integrated_reference_and_prediction"
    def migration(ref,scenario,tag):
        return next(x for x in summary if x["reference"]==ref and x["scenario"]==scenario and
                    x["response"]==tag and x["definition"]==main_method)
    refnames=("specdis","spdist")
    scenarios=("empirical","disk_rich","halo_rich")
    giant="giant_reference_5_10_to_predicted_below_2"
    dwarf="dwarf_reference_5_10_to_predicted_below_2"
    tags=("predicted_5_10_from_reference_below_5","predicted_5_10_from_reference_5_10","predicted_5_10_from_reference_above_10")
    giant_results=np.array([[float(migration(r,s,giant)["estimate"])*100 for r in refnames] for s in scenarios])
    giant_range=f"{giant_results[0].min():.1f}--{giant_results[0].max():.1f}"
    scenario_range=f"{giant_results.min():.1f}--{giant_results.max():.1f}"
    old_giant_regex=r"38--41\\%"
    old_range_regex=r"25--51\\%"
    def new_ranges(tex):
        tex=re.sub(old_giant_regex,lambda _:giant_range+r"\%",tex)
        return re.sub(old_range_regex,lambda _:scenario_range+r"\%",tex)
    branches=json.loads((analysis/"branches/complete.json").read_text())
    selection=json.loads((analysis/"systems/anchor_selection.json").read_text())
    anchors=rows(analysis/"systems/anchor_coverage.csv")
    deep_scale=rows(analysis/"deep/external_distance_overlap_common.csv")
    ids=rows(analysis/"branches/gaia_447_identities.csv")
    res=rows(analysis/"branches/luminosity_representation.csv")
    calibr=np.load(analysis/"population/calibration_draws.npz")
    corr=np.corrcoef(calibr["additive_mu"].T)[0,1]
    hits=next(r for r in branches["matched"] if r["arm"]=="historical47")
    any_pdf=np.array([r["mass_half_mag"] for r in ids if r["old47"]=="True"],float)
    rep={}
    for group in ("full_train","actual_train","IPW_train","development"):
        sub=[r for r in res if r["layer"]==group and r["old47"]=="True"]
        rep[group]=(np.median([int(r["branch_count"]) for r in sub]),np.nanmedian([float(r["branch_probability"]) for r in sub]))
    low_mass=np.median([float(r["leaf_mass_half_mag"]) for r in ids if r["old47"]=="True"])
    j_g=np.array([float(r["Mg"])>=10 for r in ids])
    assert j_g.sum()==branches["rare_Mg_ge_10"]

    def root(tex):
        start=tex.index(r"\section*{Data and Code Availability}")
        end=tex.index(r"\begin{acknowledgments}",start)
        tex=tex[:start]+tex[end:]
        tex=tex.replace("Final v1","Final v2").replace("% All figures reproduce the existing scientific-closeout delivery.",
            "% Scientific revisions and figure provenance are included in the Final v2 evidence.")
        return new_ranges(tex)
    revise("manuscript.tex",root)
    def data_section(tex):
        start=tex.index(r"\begin{deluxetable}{lr}")
        finish=tex.index(r"\end{deluxetable}",start)+len(r"\end{deluxetable}")
        chunk=tex[start:finish]
        lines=chunk.split(r"\startdata",1)[1].split(r"\enddata")[0].strip()
        table=r"""\begin{table}[!t]
\centering
\caption{The common observational sample}
\label{tab:sample}
\begin{tabular}{lr}
\toprule
Quantity & Number of sources \\
\midrule
"""+lines+r"""
\bottomrule
\end{tabular}
\end{table}
"""
        tex=tex[:start]+table+tex[finish:]
        tex=replace(tex,r"\begin{figure*}",r"\begin{figure*}[!t]")
        tex=replace(tex,'Training and the primary field-star comparisons use this common reference scale. The population-migration products in Section~\\ref{sec:population} retain the published spectroscopic scales in the definitions of reference distance and luminosity. Those scale conventions are stated at the corresponding results; both analyses use the same $S$ and the same production predictions.',
            'Training, primary field comparisons, and the population-migration analysis in Section~\\ref{sec:population} use this common reference scale. The spectroscopic luminosities and spatial population weights use the corresponding common distances. Replays on the published scales quantify sensitivity for the same sources and frozen predictions.')
        return replace(tex,"Panel (b) divides the supported weight by the full weight in each cell.",
            "Of those sampled objects, 532,160 have a PDF. Panel (b) divides their supported weight by the full weight in each cell.")
    revise("sections/02_data.tex",data_section)


    def field(tex):
        tex=caption(tex,"fig:comparison",r"""Same-star distance comparison on the common scale. Upper panels show inverse-inclusion-weighted QRF density in $0.025\times0.025$ dex bins. The attached residual strips use 0.025 dex by 0.05 mag. All six panels share a weight scale. Trends use the intersection with all three estimates, with $0.25$ dex reference bins, $N\geq24$, and effective sample size at least 20. The narrow Photdis band shows the 95\% sky-block interval of the median. Arrows mark medians outside the residual display, including the Gaia low-luminosity branch at $+8.69$ mag. Statistics use the full qualified intersections.""")
        tex=caption(tex,"fig:conditional",r"""The first five panels show inverse-inclusion-weighted Photdis errors for the SpecDis reference frame on the common scale. Colored cells require $N\geq30$, effective sample size at least 20, and at least five sky blocks. A $0.50\times0.10$ mag parent is replaced by four $0.25\times0.05$ mag cells if all four meet these requirements. Gray denotes inadequate support and white denotes absent references. Panels (a)--(e) show median modulus bias, relative-distance NMAD, the fraction with $|\Delta\mu|>1$ mag, containment of the reference center within the central 68\% interval, and its median width. Panel (f) shows the signed-parallax predictive PIT with sample sizes 5,694, 2,889, and 90. The faintest parallax intersection is predominantly nearby.""")
        start=tex.index("Their location within the training color domain")
        end=tex.index(r"\begin{figure*}",start)
        txt=rf"""The full Gaia geometry intersection at $20\leq r<21$ contains {branches['gaia_n']} sources, including {branches['supported']} with PDFs and {branches['gaia_n']-branches['supported']} with No PDF. All 447 have $M_g\geq10$ because this faint high-precision parallax intersection samples the near, low-luminosity regime. The 47 historical common-support sources are a subset and were used to identify the failure mode. A comparison with the brighter luminosity branch ($M_g\leq9$) requires the same hemisphere and Gaia quality, agreement in observed $r$ within 0.25 mag, and agreement in both dereddened colors within 0.10 mag. {hits['targets_matched']} of the 47 have a match, using {hits['controls']} distinct comparison sources in {hits['controls_blocks']} sky blocks. The same Gaia quality set has zero potential brighter-branch donors even when extended to $19.75\leq r<21.25$. The earlier unrestricted comparison had median $(r-z)_0=2.49$ versus 0.37 for the 47 sources, so it provides a comparison across different color domains.

Within the fixed two-color neighborhoods and half-magnitude luminosity windows around the 47 sources, the median local branch count is {rep['full_train'][0]:.0f} in the eligible training pool and {rep['actual_train'][0]:.0f} among actual training sources. The median local branch probabilities are {100*rep['full_train'][1]:.3f}\% before training selection, {100*rep['actual_train'][1]:.3f}\% for unweighted training, {100*rep['IPW_train'][1]:.3f}\% after reweighting, and {100*low_mass:.3f}\% in the nominal-color forest leaves. Each quantity uses the local denominator of its own representation. The median full predictive mass within 0.5 mag of the geometric modulus remains {np.median(any_pdf):.4f}. Photometric proximity therefore coexists with weak information about the low-luminosity branch on this historical intersection. Over all 292 supported Gaia sources in the magnitude bin, the corresponding median full-PDF mass is {np.nanmedian([float(r['mass_half_mag']) for r in ids]):.3f}. Among the 447 inspected low-luminosity targets, {100*branches['branch_fraction_IPW_loss']:.2f}\% have an inverse-probability-weighted branch share below half the corresponding share of the full pool. This falls below the prespecified threshold for testing a new training-sample allocation."""
        wd=analysis/"branches/white_dwarf_crossmatch.csv"
        if wd.is_file():
            nwd=sum(r["historical47"]=="True" and float(r["Pwd"] or 0)>.75 for r in rows(wd))
            txt+=rf" A Gaia-based white-dwarf catalog identifies {nwd} of the 47 with $P_{{\rm WD}}>0.75$ \citep{{GentileFusillo2021}}. These are candidate classifications based on Gaia observables."
        return tex[:start]+txt+"\n\n"+tex[end:]
    revise("sections/04_field.tex",field)

    def populations(tex):
        tex=caption(tex,"fig:clusters",r"""Distance residuals along cluster sequences. Upper panels show dereddened CMDs with the reference absolute magnitude; the common color scale displays $\Delta\mu$ with saturation beyond $\pm1.5$ mag. Black contours enclose 68\% of the smoothed count density at $r\geq20$. Lower panels show counts in $0.08\times0.10$ mag bins, orange median trends in 0.25 mag bins with at least 20 members, light bands for the individual 16th--84th percentiles, and fine error bars for the 95\% member-bootstrap median interval. Gray strips mark the cluster-wide $1\sigma$ reference scale. The vertical lines mark $r=20$. Numerical results include all supported members in the stated selections.""")
        i=tex.index(r"\subsection{Luminosity-function")
        prefix=r"""We also test whether three more distant globular clusters extend the Validation to substantially fainter LS members. We take HUGS proper-motion members with $P_{\rm member}>0.9$ \citep{Nardiello2018} and intersect them with $S$ using a 0.30 arcsec positional tolerance after propagating the J2015 HUGS coordinates using the systemic motion. We exclude ambiguous associations, close HST neighbours within 1 arcsec and 2.5 F606W mag, and identities in the calibration, training or development roles. Reference distances follow the author compilation of \citet{Baumgardt2021} and include shared Gaia/HST scale information. The selection for a continuous sequence requires at least 50 eligible PDFs at $r\geq21$ and at least 20 in one half-magnitude bin. The coverage is tabulated independently of the residuals (Table~\ref{tab:hugs}).""".replace("extend the Validation","extend the validation")
        table=r"""

\begin{deluxetable*}{lrrrrrr}
\tablecaption{Distant HUGS anchors in the frozen common sample\label{tab:hugs}}
\tablehead{\colhead{Cluster} & \colhead{$d$ (kpc)} & \colhead{HUGS $P>0.9$} & \colhead{Unique $S$} &
\colhead{Independent PDFs} & \colhead{PDFs $r\geq21$} & \colhead{Known members in fit}}
\startdata
"""
        names=("NGC_5466","NGC_5053","NGC_5024")
        role={r["system"]:r for r in rows(analysis/"systems/anchor_roles.csv")}
        for name in names:
            whole=next(r for r in anchors if r["system"]==name and r["r_high"]=="inf")
            faint=sum(int(r["independent_unblended_PDF"]) for r in anchors if r["system"]==name and float(r["r_low"]) in (21,22))
            table+=rf"{name.replace('_','~')} & ${float(whole['distance_kpc']):.2f}\pm{float(whole['sigma_kpc']):.2f}$ & {int(whole['external_p_gt_0p9']):,} & {whole['unique_S']} & {whole['independent_unblended_PDF']} & {faint} & {role[name]['fit_all_system']} \\"+"\n"
        table+=r"""\enddata
\tablecomments{Independent PDFs exclude individual role overlaps and probable blends. The final column checks known members across the cluster using the Gaia-based membership catalog and the frozen model roster. The photometric analysis uses the HUGS footprint.}
\end{deluxetable*}
"""
        if selection["chosen"]:
            chosen=", ".join(s.replace("_","~") for s in selection["chosen"])
            prefix+=rf" {chosen} meet the continuous-sequence threshold."
            table+=r"""
\begin{figure*}[t]
\centering
\includegraphics[width=\textwidth]{figures/Fig04_cluster_sequences_continued.pdf}
\caption{Continuation of Figure~\ref{fig:clusters} for the distant HUGS systems meeting the prespecified faint-coverage threshold. Curves and uncertainty layers use the same definitions.}
\label{fig:clusters-hugs}
\end{figure*}
"""
        else:
            raw_faint=[sum(int(r["PDF"]) for r in anchors if r["system"]==name and float(r["r_low"]) in (21,22)) for name in names]
            prefix+=f" The three clusters supply {raw_faint[0]}, {raw_faint[1]}, and {raw_faint[2]} PDFs at $r\\geq21$ before the role and blend exclusions. None reaches the continuous-sequence threshold, and none supplies an independent unblended PDF after the role audit."
        tex=tex[:i]+prefix+"\n"+table+"\n"+tex[i:]
        tex=replace(tex,"the full Photdis PDFs. The matrices retain the original published\nSpecDis and SPDist distance scales, while the field comparisons in\nSection~\\ref{sec:field} also evaluate their common calibration.",
            r"""the full Photdis PDFs. We use the same common reference scale as in Section~\ref{sec:field}, adding $-0.09349$ mag to SpecDis and $-0.10818$ mag to SPDist. The central reference moduli, absolute magnitudes, Galactic positions, clipped relative weights, and layer probabilities all use this scale. The source-level SPDist error includes its intrinsic 0.167 mag term once.""")
        tex=caption(tex,"fig:migration",r"""Population-dependent distance transfer on the common reference scale. The four left panels show the empirical SpecDis forward response. Each occupied reference column sums to one across assigned states, including No PDF. Hatching marks reference effective sizes below 10, and gray marks empty columns. Panel (e) shows the weighted giant reference luminosity in 0.5 mag bins, with full-reference normalization. Panel (f) shows the continuous reference CDF conditional on Photdis assignment to 5--10 kpc, including every reference class. Solid and dashed curves give SpecDis and SPDist. Gray bands show empirical 95\% sky-block intervals. The three population assumptions vary spatial, luminosity, and metallicity weights. The displayed ranges retain the central trends, and the estimates use all reference and prediction mass.""")
        start=tex.index("For reference giants at 5--10~kpc,")
        txt=""
        for ref,key in zip(refnames,("SpecDis","SPDist")):
            m,lo,hi=interval(migration(ref,"empirical",giant))
            txt+=rf" For {key} giants with reference distances of 5--10~kpc, {m}\% (95\% interval {lo}--{hi}\%) of the weighted mass is assigned below 2~kpc."
        txt+=rf" Ordinary-dwarf fractions are {float(migration('specdis','empirical',dwarf)['estimate'])*100:.2f}\% and {float(migration('spdist','empirical',dwarf)['estimate'])*100:.2f}\%, respectively. The denominator includes unsupported Photdis sources. Across the three fixed weighting scenarios the giant response spans {scenario_range}\%, reported separately from the within-scenario sampling interval."
        a,b=[migration(k,"empirical",giant) for k in refnames]
        txt+=rf""" On the same sources and frozen predictions, the common-scale changes relative to the published scales are {100*float(a['change']):+.2f} and {100*float(b['change']):+.2f} percentage points. The sample intervals use 384 resamples of 58 occupied sky blocks. We also resample the overlapping calibration-block union to propagate one scale perturbation per reference channel and draw (correlation {corr:+.2f}). Those intervals quantify the reference-scale sensitivity with fixed predictions."""
        txt+=r"""

\begin{deluxetable*}{llccc}
\tablecaption{Reference composition conditional on Photdis assignment to 5--10 kpc\label{tab:reverse}}
\tablehead{\colhead{Reference} & \colhead{Population weighting} & \colhead{$d<5$ kpc (\%)} &
\colhead{$5\leq d<10$ kpc (\%)} & \colhead{$d\geq10$ kpc (\%)}}
\startdata
"""
        for ref,label in zip(refnames,("SpecDis","SPDist")):
            for scenario in scenarios:
                p=[interval(migration(ref,scenario,k)) for k in tags]
                txt+=label+" & "+scenario.replace("_","-").capitalize()+" & "+" & ".join(rf"${v}\;[{a},{b}]$" for v,a,b in p)+r" \\"+"\n"
        txt+=r"""\enddata
\tablecomments{Brackets are 95\% sampling intervals from 384 sky-block draws at the frozen common zero points. Integrals of the CDF in Figure~\ref{fig:migration} give the three probabilities.}
\end{deluxetable*}

The response depends on the stellar population and distance selection. A photometric layer receives appreciable probability from other reference layers. The giant forward response and the cluster sequence offsets show complementary effects of luminosity ambiguity, together constraining how photometric distances redistribute Galactic populations."""
        return tex[:start]+txt.strip()+"\n"
    revise("sections/05_population.tex",populations)

    def population_appendix(tex):
        table=rows(analysis/"population/reference_layer_support.csv")
        def pick(ref,scenario,phase="giant"):
            return next(r for r in table if r["reference"]==ref and r["scenario"]==scenario and
                 r["population"]==phase and r["assignment"]=="integrated" and float(r["lo"])==5.)
        empirical=[pick(r,"empirical") for r in refnames]
        support=[(int(r["n"]),int(r["n_at_least_one_percent"]),int(r["blocks"])) for r in empirical]
        eff=["/".join(f"{float(pick(r,s)['ess']):,.0f}" for r in refnames) for s in scenarios]
        start=tex.index("The 5--10~kpc giant layer")
        end=tex.index("Percentile intervals",start)
        giant_fraction=[100*float(pick(r,"disk_rich")["lower_clipped_weight"])/float(pick(r,"disk_rich")["population_weight"])
                        for r in refnames]
        md_fraction=[100*float(pick(r,"disk_rich","metal_poor_dwarf")["lower_clipped_weight"])/float(
                         pick(r,"disk_rich","metal_poor_dwarf")["population_weight"]) for r in refnames]
        part=rf"""On the common scale, the 5--10~kpc giant layer contains {support[0][0]:,} hard-assigned SpecDis and
{support[1][0]:,} SPDist stars. The numbers with at least 1\% of their reference probability in this layer are
{support[0][1]:,} and {support[1][1]:,}, drawn from {support[0][2]} and {support[1][2]} sky blocks. The effective sample sizes
are {eff[0]} in the empirical case, {eff[1]} in the disk-rich case, and {eff[2]} in the halo-rich case.

In the disk-rich case the floor contributes {giant_fraction[0]:.2f}\%/{giant_fraction[1]:.2f}\% of the giant weight
and {md_fraction[0]:.2f}\%/{md_fraction[1]:.2f}\% of the metal-poor dwarf weight. This makes the metal-poor dwarf
response sensitive to the assumed floor.
"""
        return tex[:start]+part+tex[end:]
    revise("sections/appendix_population.tex",population_appendix)

    def deep(tex):
        tex=caption(tex,"fig:deep",r"""Deep-field measurements in ELAIS-N1 and E-COSMOS. The top row shows standardized $g$ residuals in independent microregions; the gray strips span $\pm1$ propagated standard deviation. The middle row shows two observed colors from HSC and CLAUDS MegaCam $u$. Each curve encloses 68\% of its class's mass in the smoothed count grid among common sample sources at $20\leq r<23$ with valid colors. The bottom row shows the original $\mu_{\rm Photdis}-\mu_{\rm HSC}$ density and medians for the three population weights. Purple curves and bands apply the original-model common shifts and their 16th--84th calibration intervals. The E-COSMOS shift is a candidate with a held-out score interval spanning zero. This translation of the Gaia intersection scale to fainter sources is conditional on the HSC model. The $grizy$ distance fits use dereddened magnitudes.""")
        main=[x for x in deep_scale if x["prior"]=="original" and x["reference"] in refnames]
        sentence=" On the common reference scale, the original HSC model has median HSC-minus-reference residuals of "
        sentence+=" and ".join("/".join(f"{float(r['common_median']):+.2f}" for r in main if r["field"]==f)
                                for f in ("ELAIS-N1","E-COSMOS"))
        sentence+="~mag (SpecDis/SPDist in each field)."
        return replace(tex,"only 3--6 sources per field and reference at $r\\geq20$.",
                       "only 3--6 sources per field and reference at $r\\geq20$."+sentence)
    revise("sections/06_deep.tex",deep)

    revise("sections/07_gd1.tex",lambda t:caption(t,"fig:gd1",r"""Distance PDFs and distance-window recovery for the thin GD-1 stream (left) and cocoon (right). The top row integrates individual full PDFs after subtracting the Jarvis track modulus, in common $5^\circ$ longitude and 0.10 mag residual bins. The thin-stream bins contain 20, 10, 12, 20, 52, and 38 members; the cocoon bins contain 5, 18, 17, 18, 36, and 16. Densities per magnitude include the full probability normalization. Dashed lines mark the reference and dotted lines the $\pm10\%$ distance window. The bottom row shows median-distance and integrated-PDF recovery with the same membership and fractional windows. The empirical track has no published covariance. Cocoon residuals can include physical depth relative to the thin track."""))
    revise("sections/08_discussion.tex",lambda t:new_ranges(t).replace("their published distance scales","the common reference scale"))
    revise("sections/09_conclusions.tex",new_ranges)
    revise("sections/appendix_seam.tex",lambda t:caption(t.replace("south-minus-north residual","transformed North-minus-South residual"),"fig:seam",r"""Held-out North--South overlap. Every difference is transformed North minus South. Panels (a)--(c) show band differences versus South observed $r$; panels (d)--(e) show color differences versus South dereddened $g-r$. The orange medians and bands describe individual 16th--84th percentiles. The color axis and residual share a South measurement. Panel (f) shows the two overlap-block trends over the gray cloud of 3,491 paired distance estimates. The 522 pairs at $22\leq r<23$ have joint median $+0.092$ mag and NMAD 0.408 mag. Display limits do not enter the summaries."""))
    revise("sections/appendix_sky.tex",lambda t:caption(t,"fig:sky",r"""Aitoff maps of the common low-extinction DR11 sample in Galactic coordinates. The first panel is the PSF count per square degree. The other panels sum full-PDF probability in the indicated layer and use the same geometric area, 23,720.20 square degrees in total. White includes uncovered positions and any covered pixels carrying zero weight for the displayed quantity. The distance panels show source-equivalent surface densities conditional on the stellar model."""))
    bib=target/"references.bib"
    with bib.open("a") as handle:
        handle.write(r"""
@article{Nardiello2018,
 author={Nardiello, D. and Libralato, M. and Piotto, G. and others},
 title={The Hubble Space Telescope UV Legacy Survey of Galactic Globular Clusters -- XVII. Public Catalogue Release},
 journal={MNRAS}, year={2018}, volume={481}, pages={3382--3393}, doi={10.1093/mnras/sty2515}
}
@article{GentileFusillo2021,
 author={{Gentile Fusillo}, N. P. and Tremblay, P.-E. and Cukanovaite, E. and others},
 title={A catalogue of white dwarfs in Gaia EDR3}, journal={MNRAS},
 year={2021}, volume={508}, pages={3877--3896}, doi={10.1093/mnras/stab2672}
}
""")
    (target/"README.txt").write_text("Photdis Final v2, 2026-11-29.\nCompile manuscript.tex using Tectonic or run ./build.sh with a LaTeX installation.\n"
       "The supplied Final v1 source is the base. Figures are in figures/, compact plotting data in figure_data/, and version-bound scientific evidence in evidence/.\n")


if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    for key in ("original","target","figures","analysis"):
        cli.add_argument(key,type=Path)
    a=cli.parse_args()
    main(a.original,a.target,a.figures,a.analysis)
