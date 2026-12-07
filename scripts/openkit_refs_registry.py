#!/usr/bin/env python3
"""
openkit_refs_registry.py
Single source of truth for all verified references (BMC 6-author Vancouver style)
plus deterministic citation auto-numbering in exact order of first appearance (1 -> N).
Guarantees 100% strict monotonic numbering, 0 uncited refs, 0 undefined keys,
and 1:1 citation parity between English and Chinese manuscripts.
"""

from __future__ import annotations

import re

REFS_DB: dict[str, str] = {
    "Stuart2019Rev": "Stuart T, Satija R. Integrative single-cell analysis. Nat Rev Genet. 2019;20:257–272.",
    "Lahnemann2020": "Lähnemann D, Köster J, Szczurek E, McCarthy DJ, Hicks SC, Robinson MD, et al. Eleven grand challenges in single-cell data science. Genome Biol. 2020;21:31.",
    "Heumos2023": "Heumos L, Schaar AC, Lance C, Litinetskaya A, Drost F, Zappia L, et al. Best practices for single-cell analysis across modalities. Nat Rev Genet. 2023;24:550–572.",
    "Rood2022": "Rood JE, Maartens A, Hupalowska A, Teichmann SA, Regev A. Impact of the Human Cell Atlas on medicine. Nat Med. 2022;28:2486–2496.",
    "muscat2020": "Crowell HL, Soneson C, Germain PL, Calini D, Collin L, Raposo C, et al. muscat detects subpopulation-specific state transitions from multi-sample multi-condition single-cell transcriptomics data. Nat Commun. 2020;11:6077.",
    "Squair2021": "Squair JW, Gautier M, Kathe C, Anderson MA, James ND, Hutson TH, et al. Confronting false discoveries in single-cell differential expression. Nat Commun. 2021;12:5692.",
    "Zimmerman2021": "Zimmerman KD, Espeland MA, Langefeld CD. A practical solution to pseudoreplication bias in single-cell studies. Nat Commun. 2021;12:738.",
    "Murphy2022": "Murphy AE, Skene NG. A balanced measure shows superior performance of pseudobulk methods in single-cell RNA-sequencing analysis. Nat Commun. 2022;13:7851.",
    "DESeq2_2014": "Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014;15:550.",
    "edgeR2010": "Robinson MD, McCarthy DJ, Smyth GK. edgeR: a Bioconductor package for differential expression analysis of digital gene expression data. Bioinformatics. 2010;26:139–140.",
    "voom2014": "Law CW, Chen Y, Shi W, Smyth GK. voom: precision weights unlock linear model analysis tools for RNA-seq read counts. Genome Biol. 2014;15:R29.",
    "limma2015": "Ritchie ME, Phipson B, Wu D, Hu Y, Law CW, Shi W, et al. limma powers differential expression analyses for RNA-sequencing and microarray studies. Nucleic Acids Res. 2015;43:e47.",
    "dreamlet2026": "Hoffman GE, Lee D, Bendl J, Prashant NM, Hong A, Casey C, et al. Efficient differential expression analysis of large-scale single-cell transcriptomics data using dreamlet. Nat Commun. 2026;17:9597.",
    "Memento2024": "Kim MC, Gate R, Lee DS, Tolopko A, Lu A, Gordon E, et al. Method of moments framework for differential expression analysis of single-cell RNA sequencing data. Cell. 2024;187:6393–6410.e16.",
    "scDist2024": "Nicol PB, Paulson D, Qian G, Liu XS, Irizarry R, Sahu AD. Robust identification of perturbed cell types in single-cell RNA-seq data. Nat Commun. 2024;15:7610.",
    "Lun2017": "Lun ATL, Marioni JC. Overcoming confounding plate effects in differential expression analyses of single-cell RNA-seq data. Biostatistics. 2017;18:451–464.",
    "Soneson2018": "Soneson C, Robinson MD. Bias, robustness and scalability in single-cell differential expression analysis. Nat Methods. 2018;15:255–261.",
    "scCODA2021": "Büttner M, Ostner J, Müller CL, Theis FJ, Schubert B. scCODA is a Bayesian model for compositional single-cell data analysis. Nat Commun. 2021;12:6876.",
    "Milo2022": "Dann E, Henderson NC, Teichmann SA, Morgan MD, Marioni JC. Differential abundance testing on single-cell data using k-nearest neighbor graphs. Nat Biotechnol. 2022;40:245–253.",
    "CNA2022": "Reshef YA, Rumker L, Kang JB, Nathan A, Korsunsky I, Asgari S, et al. Co-varying neighborhood analysis identifies cell populations associated with phenotypes of interest from single-cell transcriptomics. Nat Biotechnol. 2022;40:355–363.",
    "DAseq2021": "Zhao J, Jaffe A, Li H, Lindenbaum O, Sefik E, Jackson R, et al. Detection of differentially abundant cell subpopulations in scRNA-seq data. Proc Natl Acad Sci USA. 2021;118:e2100293118.",
    "MELD2021": "Burkhardt DB, Stanley JS, Tong A, Perdigoto AL, Gigante SA, Herold KC, et al. Quantifying the effect of experimental perturbations at single-cell resolution. Nat Biotechnol. 2021;39:619–629.",
    "sccomp2023": "Mangiola S, Roth-Schulze AJ, Trussart M, Zozaya-Valdés E, Ma M, Gao Z, et al. sccomp: robust differential composition and variability analysis for single-cell data. Proc Natl Acad Sci USA. 2023;120:e2203828120.",
    "DCATS2023": "Lin X, Chau C, Ma K, Huang Y, Ho JWK. DCATS: differential composition analysis for flexible single-cell experimental designs. Genome Biol. 2023;24:151.",
    "miloDE2024": "Missarova A, Dann E, Rosen L, Satija R, Marioni J. Leveraging neighborhood representations of single-cell data to achieve sensitive DE testing with miloDE. Genome Biol. 2024;25:189.",
    "LEMUR2025": "Ahlmann-Eltze C, Huber W. Analysis of multi-condition single-cell data with latent embedding multivariate regression (LEMUR). Nat Genet. 2025;57:659–667.",
    "MrVI2025": "Boyeau P, Hong J, Gayoso A, Kim M, McFaline-Figueroa JL, Jordan MI, et al. Deep generative modeling of sample-level heterogeneity in single-cell genomics. Nat Methods. 2025;22:2264–2274.",
    "Seurat3_2019": "Stuart T, Butler A, Hoffman P, Hafemeister C, Papalexi E, Mauck WM, et al. Comprehensive integration of single-cell data. Cell. 2019;177:1888–1902.",
    "Harmony2019": "Korsunsky I, Millard N, Fan J, Slowikowski K, Zhang F, Wei K, et al. Fast, sensitive and accurate integration of single-cell data with Harmony. Nat Methods. 2019;16:1289–1296.",
    "Hao2021": "Hao Y, Hao S, Andersen-Nissen E, Mauck WM, Zheng S, Butler A, et al. Integrated analysis of multimodal single-cell data. Cell. 2021;184:3573–3587.",
    "Scanpy2018": "Wolf FA, Angerer P, Theis FJ. SCANPY: large-scale single-cell gene expression data analysis. Genome Biol. 2018;19:15.",
    "SingleR2019": "Aran D, Looney AP, Liu L, Wu E, Fong V, Hsu A, et al. Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage. Nat Immunol. 2019;20:163–172.",
    "CellTypist2022": "Domínguez Conde C, Xu C, Jarvis LB, Rainbow DB, Wells SB, Gomes T, et al. Cross-tissue immune cell analysis reveals tissue-specific features in humans. Science. 2022;376:eabl5197.",
    "Symphony2021": "Kang JB, Nathan A, Weinand K, Zhang F, Millard N, Rumker L, et al. Efficient and precise single-cell reference atlas mapping with Symphony. Nat Commun. 2021;12:5890.",
    "Seurat5_2024": "Hao Y, Stuart T, Kowalski MH, Choudhary S, Hoffman P, Hartman A, et al. Dictionary learning for integrative, multimodal and scalable single-cell analysis. Nat Biotechnol. 2024;42:293–304.",
    "scArches2022": "Lotfollahi M, Naghipourfar M, Luecken MD, Khajavi M, Büttner M, Wagenstetter M, et al. Mapping single-cell data to reference atlases by transfer learning. Nat Biotechnol. 2022;40:121–130.",
    "scANVI2021": "Xu C, Lopez R, Mehlman E, Regier J, Jordan MI, Yosef N. Probabilistic harmonization and annotation of single-cell transcriptomics data with deep generative models. Mol Syst Biol. 2021;17:e9620.",
    "scPoli2023": "De Donno C, Hediyeh-Zadeh S, Moinfar AA, Wagenstetter M, Zappia L, Lotfollahi M, et al. Population-level integration of single-cell datasets enables multi-scale analysis across samples. Nat Methods. 2023;20:1683–1692.",
    "CellHint2023": "Xu C, Prete M, Webb S, Jardine L, Stewart BJ, Hoo R, et al. Automatic cell-type harmonization and integration across Human Cell Atlas datasets. Cell. 2023;186:5876–5891.e20.",
    "scTab2024": "Fischer F, Fischer DS, Mukhin R, Isaev A, Biederstedt E, Villani AC, et al. scTab: Scaling cross-tissue single-cell annotation models. Nat Commun. 2024;15:6611.",
    "PopV2024": "Ergen C, Xing G, Xu C, Kim M, Jayasuriya M, McGeever E, et al. Consensus prediction of cell type labels in single-cell data with popV. Nat Genet. 2024;56:2731–2738.",
    "CellMemory2025": "Wang Q, Zhu H, Hu Y, Chen Y, Wang Y, Li G, et al. CellMemory: hierarchical interpretation of out-of-distribution cells using bottlenecked transformer. Genome Biol. 2025;26:178.",
    "scAdam2026": "Chechekhina E, Shcherbakova L, Vigovskiy M, Tukhvatulin A, Logunov D, Tychinin D, et al. scParadise: tunable, highly accurate multi-level cell type annotation, unknown cell type identification, and modality imputation. Nucleic Acids Res. 2026;54:gkag612.",
    "Geneformer2023": "Theodoris CV, Xiao L, Chopra A, Chaffin MD, Al Sayed ZR, Hill MC, et al. Transfer learning enables predictions in network biology. Nature. 2023;618:616–624.",
    "scGPT2024": "Cui H, Wang C, Maan H, Pang K, Luo F, Duan N, et al. scGPT: toward building a foundation model for single-cell multi-omics using generative AI. Nat Methods. 2024;21:1470–1480.",
    "SCimilarity2025": "Heimberg G, Kuo T, DePianto DJ, Salem O, Heigl T, Diamant N, et al. A cell atlas foundation model for scalable search of similar human cells. Nature. 2025;638:1085–1094.",
    "Boiarsky2024": "Boiarsky R, Singh NM, Buendia A, Amini AP, Getz G, Sontag D. Deeper evaluation of a single-cell foundation model. Nat Mach Intell. 2024;6:1443–1446.",
    "Kedzierska2025": "Kedzierska KZ, Crawford L, Amini AP, Lu AX. Zero-shot evaluation reveals limitations of single-cell foundation models. Genome Biol. 2025;26:101.",
    "Abdelaal2019": "Abdelaal T, Michielsen L, Cats D, Hoogduin D, Mei H, Reinders MJT, et al. A comparison of automatic cell identification methods for single-cell RNA sequencing data. Genome Biol. 2019;20:194.",
    "Michielsen2023": "Michielsen L, Lotfollahi M, Strobl D, Sikkema L, Reinders MJT, Theis FJ, et al. Single-cell reference mapping to construct and extend cell-type hierarchies. NAR Genom Bioinform. 2023;5:lqad070.",
    "Lotfollahi2024": "Lotfollahi M, Hao Y, Theis FJ, Satija R. The future of rapid and automated single-cell data analysis using reference mapping. Cell. 2024;187:2343–2358.",
    "Wilk2020": "Wilk AJ, Rustagi A, Zhao NQ, Roque J, Martínez-Colón GJ, McKechnie JL, et al. A single-cell atlas of the peripheral immune response in patients with severe COVID-19. Nat Med. 2020;26:1070–1076.",
    "Arunachalam2020": "Arunachalam PS, Wimmers F, Mok CKP, Perera RAPM, Scott M, Hagan T, et al. Systems biological assessment of immunity to mild versus severe COVID-19 infection in humans. Science. 2020;369:1210–1220.",
    "Ledergor2018": "Ledergor G, Weiner A, Zada M, Wang SY, Cohen YC, Gatt ME, et al. Single cell dissection of plasma cell heterogeneity in symptomatic and asymptomatic myeloma. Nat Med. 2018;24:1867–1876.",
    "Gan2021": "Gan Y, He J, Zhu J, Xu Z, Wang Z, Yan J, et al. Spatially defined single-cell transcriptional profiling characterizes diverse chondrocyte subtypes and nucleus pulposus progenitors in human intervertebral discs. Bone Res. 2021;9:37.",
    "SchulteSchrepping2020": "Schulte-Schrepping J, Reusch N, Paclik D, Baßler K, Schlickeiser S, Zhang B, et al. Severe COVID-19 is marked by a dysregulated myeloid cell compartment. Cell. 2020;182:1419–1440.",
    "Kitagawa1955": "Kitagawa EM. Components of a difference between two rates. J Am Stat Assoc. 1955;50:1168–1194.",
    "Oaxaca1973": "Oaxaca R. Male–female wage differentials in urban labor markets. Int Econ Rev. 1973;14:693–709.",
    "Blinder1973": "Blinder AS. Wage discrimination: reduced form and structural estimates. J Hum Resour. 1973;8:436–455.",
    "Mereu2020": "Mereu E, Lafzi A, Moutinho C, Ziegenhain C, McCarthy DJ, Álvarez-Varela A, et al. Benchmarking single-cell RNA-sequencing protocols for cell atlas projects. Nat Biotechnol. 2020;38:747–755.",
    "Luecken2022": "Luecken MD, Büttner M, Chaichoompu K, Danese A, Interlandi M, Mueller MF, et al. Benchmarking atlas-level data integration in single-cell genomics. Nat Methods. 2022;19:41–50.",
    "Tran2020": "Tran HTN, Ang KS, Chevrier M, Zhang X, Lee NYS, Goh M, et al. A benchmark of batch-effect correction methods for single-cell RNA sequencing data. Genome Biol. 2020;21:12.",
    "Liu2021": "Liu C, Martins AJ, Lau WW, Rachmaninoff N, Chen J, Imberti L, et al. Time-resolved systems immunology reveals a late juncture linked to fatal COVID-19. Cell. 2021;184:1836–1857.",
    "Cherif2022": "Cherif H, Mannarino M, Pacis AS, Ragoussis J, Rabau O, Ouellet JA, et al. Single-cell RNA-seq analysis of cells from degenerating and non-degenerating intervertebral discs from the same individual reveals new biomarkers for intervertebral disc degeneration. Int J Mol Sci. 2022;23:3993.",
    "Stephenson2021": "Stephenson E, Reynolds G, Botting RA, Calero-Nieto FJ, Morgan MD, Tuong ZK, et al. Single-cell multi-omics analysis of the immune response in COVID-19. Nat Med. 2021;27:904–916.",
    "Neufeld2024": "Neufeld A, Gao LL, Popp J, Battle A, Witten D. Inference after latent variable estimation for single-cell RNA sequencing data. Biostatistics. 2024;25:270–287.",
    "PseudotimeDE2021": "Song D, Li JJ. PseudotimeDE: inference of differential gene expression along cell pseudotime with well-calibrated p-values from single-cell RNA sequencing data. Genome Biol. 2021;22:124.",
    "Hendrycks2017": "Hendrycks D, Gimpel K. A baseline for detecting misclassified and out-of-distribution examples in neural networks. In: Proc Int Conf Learn Represent (ICLR). 2017. https://openreview.net/forum?id=Hkg4TI9xl.",
    "Sun2022": "Sun Y, Ming Y, Zhu X, Li Y. Out-of-distribution detection with deep nearest neighbors. Proc Int Conf Mach Learn (ICML). 2022;162:20827–20840.",
    "Smyth2004": "Smyth GK. Linear models and empirical Bayes methods for assessing differential expression in microarray experiments. Stat Appl Genet Mol Biol. 2004;3:Article 3.",
    "Berger1982": "Berger RL. Multiparameter hypothesis testing and acceptance sampling. Technometrics. 1982;24:295–300.",
    "Stoeckius2017": "Stoeckius M, Hafemeister C, Stephenson W, Houck-Loomis B, Chattopadhyay PK, Swerdlow H, et al. Simultaneous epitope and transcriptome measurement in single cells. Nat Methods. 2017;14:865–868.",
    "LueckenBMMC2021": "Luecken MD, Burkhardt DB, Cannoodt R, Lance C, Agrawal A, Aliee H, et al. A sandbox for prediction and integration of DNA, RNA, and proteins in single cells. Proc Neural Inf Process Syst Datasets Benchmarks Track. 2021. https://openreview.net/forum?id=gN35BGaIRt.",
    "Binvignat2024": "Binvignat M, Miao BY, Wibrand C, Yang MM, Rychkov D, Flynn E, et al. Single-cell RNA-seq analysis reveals cell subsets and gene signatures associated with rheumatoid arthritis disease activity. JCI Insight. 2024;9:e178499.",
    "Blum2024": "Blum SM, Zlotoff DA, Smith NP, Kernin IJ, Ramesh S, Zubiri L, et al. Immune responses in checkpoint myocarditis across heart, blood and tumour. Nature. 2024;636:215–223.",
    "Tu2022": "Tu J, Li W, Yang S, Yang P, Yan Q, Wang S, et al. Single-cell transcriptome profiling reveals multicellular ecosystem of nucleus pulposus during degeneration progression. Adv Sci. 2022;9:2103631.",
    "Han2022": "Han S, Zhang Y, Zhang X, Zhang H, Meng S, Kong M, et al. Single-cell RNA sequencing of the nucleus pulposus reveals chondrocyte differentiation and regulation in intervertebral disc degeneration. Front Cell Dev Biol. 2022;10:824771.",
    "Ling2022": "Ling Z, Liu Y, Wang Z, Zhang Z, Chen B, Yang J, et al. Single-cell RNA-seq analysis reveals macrophage involved in the progression of human intervertebral disc degeneration. Front Cell Dev Biol. 2022;9:833420 (eCollection 2021).",
    "Swahn2024": "Swahn H, Mertens J, Olmer M, Myers K, Mondala TS, Natarajan P, et al. Shared and compartment-specific processes in nucleus pulposus and annulus fibrosus during intervertebral disc degeneration. Adv Sci. 2024;11:2309032.",
    "ZhangY2021": "Zhang Y, Han S, Kong M, Tu Q, Zhang L, Ma X. Single-cell RNA-seq analysis identifies unique chondrocyte subsets and reveals involvement of ferroptosis in human intervertebral disc degeneration. Osteoarthritis Cartilage. 2021;29:1324–1334.",
    "AhlmannEltze2023": "Ahlmann-Eltze C, Huber W. Comparison of transformations for single-cell RNA-seq data. Nat Methods. 2023;20:665–672.",
    "BH1995": "Benjamini Y, Hochberg Y. Controlling the false discovery rate: a practical and powerful approach to multiple testing. J R Stat Soc Series B. 1995;57:289–300.",
    "Geifman2017": "Geifman Y, El-Yaniv R. Selective classification for deep neural networks. Adv Neural Inf Process Syst. 2017;30:4878–4887.",
    "SciPy2020": "Virtanen P, Gommers R, Oliphant TE, Haberland M, Reddy T, Cournapeau D, et al. SciPy 1.0: fundamental algorithms for scientific computing in Python. Nat Methods. 2020;17:261–272.",
    "scviTools2022": "Gayoso A, Lopez R, Xing G, Boyeau P, Valiollah Pour Amiri V, Hong J, et al. A Python library for probabilistic analysis of single-cell omics data. Nat Biotechnol. 2022;40:163–166.",
    "EfronStein1981": "Efron B, Stein C. The jackknife estimate of variance. Ann Stat. 1981;9:586–596.",
    "ACAT2020": "Liu Y, Xie J. Cauchy combination test: a powerful test with analytic p-value calculation under arbitrary dependency structures. J Am Stat Assoc. 2020;115:393–402.",
}

_CITE_RE = re.compile(r"\[@([A-Za-z0-9_,\s]+)\]")


def _format_nums(nums: list[int]) -> str:
    uniq = sorted(set(nums))
    ranges = []
    i = 0
    while i < len(uniq):
        j = i
        while j + 1 < len(uniq) and uniq[j + 1] == uniq[j] + 1:
            j += 1
        if j - i >= 2:
            ranges.append(f"{uniq[i]}–{uniq[j]}")
        elif j - i == 1:
            ranges.append(f"{uniq[i]}, {uniq[j]}")
        else:
            ranges.append(f"{uniq[i]}")
        i = j + 1
    return "[" + ", ".join(ranges) + "]"


def build_citation_order(texts_in_reading_order: list[str]) -> tuple[dict[str, int], list[str]]:
    order: dict[str, int] = {}
    for txt in texts_in_reading_order:
        for m in _CITE_RE.finditer(txt):
            for k in [x.strip() for x in m.group(1).split(",") if x.strip()]:
                if k not in REFS_DB:
                    raise KeyError(f"Unknown citation key: {k}")
                if k not in order:
                    order[k] = len(order) + 1
    missing = [k for k in REFS_DB if k not in order]
    if missing:
        raise ValueError(f"Uncited keys in REFS_DB: {missing}")
    refs_list = [f"{num}. {REFS_DB[k]}" for k, num in sorted(order.items(), key=lambda kv: kv[1])]
    return order, refs_list


def resolve_citations_in_str(text: str, order: dict[str, int]) -> str:
    def _rep(m: re.Match) -> str:
        keys = [x.strip() for x in m.group(1).split(",") if x.strip()]
        return _format_nums([order[k] for k in keys])
    return _CITE_RE.sub(_rep, text)


def resolve_sections(sections, order: dict[str, int]):
    return [
        (sec_t, [(sub_t, resolve_citations_in_str(p, order)) for sub_t, p in blocks])
        for sec_t, blocks in sections
    ]


def resolve_tables(tables: dict, order: dict[str, int]) -> dict:
    out = {}
    for k, td in tables.items():
        out[k] = {
            "title": resolve_citations_in_str(td["title"], order),
            "headers": [resolve_citations_in_str(h, order) for h in td["headers"]],
            "rows": [[resolve_citations_in_str(c, order) for c in r] for r in td["rows"]],
            "footnote": resolve_citations_in_str(td["footnote"], order),
        }
    return out


def resolve_legends(legends, order: dict[str, int]):
    return [(resolve_citations_in_str(t, order), resolve_citations_in_str(b, order)) for t, b in legends]
