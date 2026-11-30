#!/usr/bin/env python3
"""
P2_OpenKit_v24_03b_content_zh.py
Complete, fluent, high-standard academic Chinese full-text translation of the
OpenKit (v24 Genome Biology Target Upgrade: 10 Human Systems, 1,279,832
Cells, 340 Donors, Timestamp-Locked Blinded 96-Donor 192-ADT External Validation
[E-MTAB-10026] + NAR 2026 scAdam Benchmark, Pure-Vector No-AI Figures,
Exhaustive 40-Row S45 Input Manifest, Split Wilk/BMMC Repeatability Scope,
Zero 'Prospective'/'Pre-Registered' Misnomers, and <= 225 mm Print-Box Budget).
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

_V17 = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/results/v17_sprint_audit")


def _v25_sinsuff_paragraph_zh() -> str:
    """Dynamically builds the 100% TSV-verified Chinese v26 4-method S_insuff validation paragraph."""
    p_m = _V17 / "V26_Sinsuff_4Method_IndependentValidation.tsv"
    p_j = _V17 / "V26_Sinsuff_4Method_SymmetricJK_CIs.tsv"
    p_r = _V17 / "V25_Sinsuff_3Way_vs_2Way_RNATransfer_Check.tsv"
    p_s = _V17 / "V26_Sinsuff_SentinelGenes_Audit.tsv"
    p_b = _V17 / "V26_BMMC_CaseOnlyEmergent_4Method_Audit.tsv"
    dm = pd.read_csv(p_m, sep="\t")
    dma = dm[dm["GeneSet"] == "AllExpressed"].set_index(["Scenario", "Method"])
    dj = pd.read_csv(p_j, sep="\t").set_index(["Scenario", "Comparator"])
    dr = pd.read_csv(p_r, sep="\t")
    ds = pd.read_csv(p_s, sep="\t")
    db = pd.read_csv(p_b, sep="\t").groupby(["Label_Source", "Method"])[
        ["Unident_FC_Cov20", "FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20"]
    ].mean()

    def pct(sc, m, col): return f"{float(dma.loc[(sc, m), col]) * 100:.1f}%"
    def jci(sc, comp, c_pt, c_lo, c_hi):
        r = dj.loc[(sc, comp)]
        return f"{float(r[c_pt]):+.1f} pp [{float(r[c_lo]):+.1f}, {float(r[c_hi]):+.1f}]"

    r_cd14 = dr[dr["Scenario"] == "Ctrl_Asym_CD14_Mono_0Hlt"]
    max_sins_rna = int(r_cd14["N_Sinsuff_Triggered"].max())
    ok_rna_u20 = float(r_cd14[r_cd14["RNA_Architecture"] == "OpenKit_v2_RNA"]["TwoWay_Unident_FC_Cov20"].iloc[0]) * 100.0
    s_isg = ds[ds["Scenario"] == "EMTAB_Pure192ADT_CD169hi"]
    isg_2w = int((s_isg["2W_Forced_Call"] == "Within_Called").sum())
    isg_3w = int((s_isg["OpenKit_3Way_Call"] == "Within_Called").sum())
    bm_r = db.loc["OpenKit_RNA_EndToEnd"]
    bm_a = db.loc["Exact_134ADT_Labels"]

    return (
        "鉴于 12 态 E-MTAB-10026 面板中存在 0 个单臂支持不足状态（S_insuff），我们专门实施了独立队列验证，将 OpenKit 三分解（S_insuff）"
        "与三类严格匹配的两分解基线并列比较——经典强制两分解（2W_Forced）、删除 S_insuff 细胞后重归一化共享比例的可弃权两分解（2W_DropReNorm），"
        "以及屏蔽 S_insuff 但不在 Berger IUT 内引入 Y_unident 的可弃权双项 IUT 两分解（2W_Shared2IUT）——全程冻结细胞标签 W、协变量设计 X 及同一 "
        "t_dom 评分后端（v26 协议补充；补充说明 S6；附图 S6；附表 S51–S55）。关键修正包括：严格仅以真实状态内基因作为分母计算纯状态内召回"
        "（联合前 20% 中的 PureWithin_Rec20 与按 score_dom_within 排序的 PureWithin_WTop20，彻底区分于含组成项的 Power_cov20）；"
        "增设不依赖 OpenKit 三分解公式的独立分层逐态供者 OLS 归因真值（Indep_WTop20）；并严格将零阳性情景（N_Unident = 0）标注为不可估计（N/E）而非 0.00。"
        "首先，在骨髓 BMMC CaseOnly_EmergentState（4 组跨外折缺失情景；附表 S55；附图 S6A–B）中，OpenKit 三分解在端到端 RNA 迁移下将 20% 覆盖不可辨识误归因"
        f"相对全部三类两分解基线均压低约一半（2W_Forced {bm_r.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}%、2W_DropReNorm "
        f"{bm_r.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}%、2W_Shared2IUT {bm_r.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}% → "
        f"OpenKit_3Way {bm_r.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}%；FAR@10% {bm_r.loc['2W_Forced','FAR10']*100:.1f}%/"
        f"{bm_r.loc['2W_DropReNorm','FAR10']*100:.1f}%/{bm_r.loc['2W_Shared2IUT','FAR10']*100:.1f}% → {bm_r.loc['OpenKit_3Way','FAR10']*100:.1f}%；"
        f"PureWithin_WTop20 {bm_r.loc['OpenKit_3Way','PureWithin_WTop20']*100:.1f}%），在精确 134-ADT 标签下彻底降至 "
        f"{bm_a.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}%（对照 {bm_a.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}% / "
        f"{bm_a.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}% / {bm_a.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}%）。"
        "其次，在 Tier A 天然零删除外周血情景中，参考规则判定全部三组天然情景的 N_Unident_GT = 0，故不可辨识误归因率严格为 N/E（无法直接验证该项下降）；"
        "但在 E-MTAB-10026 纯抗体 CD14_Mono_CD169hi（2,107 COVID vs 8 健康细胞）上，三分解仍将总体 FAR@10% 由 32.3%（2W_Forced 及 2W_DropReNorm）"
        f"降至 28.0%（21/21 块全胜，对称 95% CI {jci('EMTAB_Pure192ADT_CD169hi','2W_Forced','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}）、"
        f"将 PureWithin_WTop20 由 61.2%/62.7% 提至 67.0%（21/21 胜）、将独立分层 OLS 召回 Indep_WTop20 由 35.6% 提至 38.3%（21/21 胜，N = 371）、"
        f"将校准 PureWithin_FDR05 由 71.5% 提至 74.5%（多救回 ISG15、MX1、OAS1：{isg_2w}/{len(s_isg)} → {isg_3w}/{len(s_isg)}；附表 S54），"
        f"而相对最接近的可弃权基线 2W_Shared2IUT 差值接近零（ΔPureWithin_WTop20 = {jci('EMTAB_Pure192ADT_CD169hi','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}，"
        f"ΔPureWithin_FDR05 = {jci('EMTAB_Pure192ADT_CD169hi','2W_Shared2IUT','Delta_WiFDR05_pp','CI95_WiFDR05_Lo','CI95_WiFDR05_Hi')}）；"
        f"未删减临床 51 亚群（FAR@10% 51.7% → 40.3%，PureWithin_WTop20 66.8%/65.7% → 74.2%，对 2W_Shared2IUT {jci('EMTAB_Clinical_FullClustering','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}，"
        "FDR≤0.05 召回 53.7% → 35.6% [2W_Shared2IUT 为 39.6%]）与 Wilk Activated Granulocyte（PureWithin_WTop20 维持 98.4%，"
        f"对 2W_Shared2IUT {jci('Wilk_Natural_ActivatedGranulocyte','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}）共同证实当 N_Unident = 0 时三分解与 2W_Shared2IUT 差值近零。"
        "第三，在 Tier B 受控纯抗体不对称支持验证（0 名与 1 名健康供者边界）中，三分解在三大谱系上以 100% 对称 21 块刀切法显著优于 2W_Forced 与可弃权 2W_DropReNorm，"
        f"而在纯状态内排序上与 2W_Shared2IUT 差值近零（Plasmablast {jci('Ctrl_Asym_Plasmablast_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}、"
        f"RBC {jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}、"
        f"CD14_Mono {jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}；附图 S6D）："
        f"Plasmablast（N_Unid = 5；PureWithin_WTop20 63.2% → 77.2%，{jci('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}；"
        f"Indep_WTop20 32.7% → 39.8%；FAR@10% 32.7% → 17.3%，{jci('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}）、"
        f"RBC_CD235ab（N_Unid = 2；PureWithin_WTop20 62.2% → 83.5%，{jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}；"
        f"FAR@10% 28.3% → 5.7%，{jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_DropReNorm','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}；且 2W_DropReNorm 误报 1/2 不可辨识基因而三分解 0/2），"
        "以及 CD14_Mono（N_Unid = 716；三分解相对 2W_Shared2IUT 的决定性增量在于将 Unident_FC@20% 由 2W_Forced 23.3%、2W_DropReNorm 19.2% 与 2W_Shared2IUT 14.3% 彻底降至 0.0%，"
        f"相对 2W_Shared2IUT {jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_UnidFC20_pp','CI95_UnidFC20_Lo','CI95_UnidFC20_Hi')}，21/21 胜，并恢复全组织精确守恒 [2W_Shared2IUT 最大误差 0.84]；"
        f"PureWithin_WTop20 由 52.3% 跃至 100.0%，{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}；"
        f"独立分层 OLS Indep_WTop20 由 30.7% 升至 40.3%，{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_DropReNorm','Delta_IndepWTop20_pp','CI95_IndepWTop20_Lo','CI95_IndepWTop20_Hi')}，21/21 胜；"
        "而 2W_DropReNorm 在 FDR≤0.05 下误报高达 190/716 例不可辨识基因且 FAR@10% 恶化至 92.3%）。"
        "上述结果同时明确了三项运行代价与瓶颈（附图 S6C–D；附表 S51、S53）：（1）在 CD14_Mono 上，因 436 个真实组成偏移基因占据联合前 20% 名额，"
        "联合前 20% 纯状态内召回 PureWithin_Rec20 由 60.5%/52.3% 降至 29.1%，但按纯状态内得分排序 WTop20 达 100.0%；"
        "（2）在受控高方差单臂区室中，名义 FDR≤0.05 召回率显着收缩以换取零不可辨识误判（Plasmablast 74.5%/71.0% → 56.7% [2W_Shared2IUT 61.3%]；"
        "RBC_CD235ab 77.0%/72.4% → 11.9% [2W_Shared2IUT 12.8%]；CD14_Mono 37.2%/81.4% → 0.0% [2W_Shared2IUT 1.2%]）；"
        "（3）在全部五种冻结 RNA 迁移模型下（附表 S53），轻微对照组跨谱系串漏（≥2 健康供者各漏入 ≥2 细胞）"
        f"导致 N_Sinsuff_Triggered = {max_sins_rna}（OpenKit RNA Unident_FC@20% 维持 {ok_rna_u20:.1f}%），提示纯 RNA 端到端标签能否洁净保留供者支持缺口仍是实用瓶颈。"
    )


META_ZH = {
    "article_type": "方法论文  |  开放获取（英文原稿完整中文译本）",
    "journal_tag": "OpenKit — 完整中文学术译本（对照 Genome Biology 顶刊规范）",
    "title": (
        "开放集三分解归因框架显式隔离不可辨识细胞状态贡献并在多供者单细胞队列中分离细胞组成偏移与协变量校正后的状态内表达变化"
    ),
    "running_title": "OpenKit：开放集三分解与不可辨识状态贡献显式隔离",
    "authors": "张江1,2*，董子涵2，李明2",
    "affiliations": (
        "1 复旦大学附属华山医院骨科，上海，中国；2 深圳大学医学部，深圳，中国。"
        "*通讯作者：张江（2022221216@email.szu.edu.cn）；共同作者邮箱：董子涵（18594277504@163.com），李明（lingmingwry@163.com）。"
    ),
    "keywords": [
        "单细胞 RNA 测序",
        "伪体（Pseudobulk）差异表达分析",
        "细胞组成混杂",
        "开放集分布外（OOD）检测",
        "Kitagawa–Oaxaca–Blinder 精确分解",
        "经验贝叶斯调节推断",
        "跨平台参考图谱迁移",
        "人类椎间盘退变（IVDD）",
    ],
}

ABSTRACT_ZH = (
    "在多供者单细胞队列中，当患病组织存在参考图谱未涵盖的细胞状态或跨测序平台偏移时，将细胞组成偏移与细胞状态内固有转录变化分离常告失效。"
    "本文提出 OpenKit（openkit-sc），整合全转录组文库 CP10K 归一化、数据集内按基因列标准化的球面分布外（OOD）门控、"
    "供者和谐化多簇 OOD 细分、对缺乏双臂供者支持状态（S_insuff）的显式隔离，以及任意协变量下的精确代数守恒（≤1.24×10⁻¹⁴）。"
    "在涵盖 9 项独立人类研究（10 套测序队列、340 名去重供者、1,279,832 个细胞）的评测中，多簇 OOD 将骨髓参考缺失误差由单箱 24.6% 骤降至 0.31%；"
    "显式隔离 S_insuff 在骨髓端到端 RNA 上将不可辨识误归因减半（13.6%→6.8%），并在受控 CD14 单核细胞固定 192-ADT 标签下将其清零（23.3%→0.0%，代价为名义 FDR≤0.05 召回 0%；纯 RNA 迁移受串漏影响仍为 18.5%），"
    "而在高覆盖自然血液队列上仅用 33 秒纯 CPU 运行且未确立相对强基线优势。"
)

TABLES_ZH = {
    "Table_1": {
        "title": "表 1. 经过完整审计的人类单细胞基准与临床验证队列清单（9 项独立研究 / 10 套测序队列，1,279,832 个质控细胞，340 名去重供者）。",
        "headers": ["人类单细胞系统 / 队列", "研究角色", "测序平台 / 模态", "质控细胞数", "供者数", "真值基准 / 临床审计目标", "协变量设计矩阵"],
        "rows": [
            ["PBMC 3' 参考图谱（Hao 等，GSE164378）§", "健康参考图谱", "10x 3' CITE-seq", "161,764", "8§", "8 个主要白细胞谱系", "组盲参考构建"],
            ["BMMC 134-ADT（GSE194122）", "开发/受控缺失（30组合）", "10x 3' + 134-ADT", "90,261", "9", "正交 134-ADT CLR 蛋白真值", "未校正及 4v4 零假设"],
            ["COVID-19 39-ADT（GSE155673）", "开发/自然缺失与纯ADT", "10x 3' + 39-ADT", "56,482", "12", "作者参考归因 + 纯39-ADT零RNA", "~Cond (+Age+Sex)"],
            ["Wilk COVID-19（GSE150728）", "开发/跨平台迁移", "Seq-Well 微孔", "44,721", "13", "AuthorCoarse13 与 Fine20", "~Condition"],
            ["MARS-seq 骨髓瘤（GSE117156）*", "回顾性外部验证 1（预锁定）", "板式 MARS-seq", "54,753", "66", "作者骨髓归因 + B谱系缺失测试", "~MM_Status"],
            ["Liu COVID-19 5'（GSE161918）*", "回顾性外部验证 2（预锁定）", "10x 5' v1", "125,117", "46", "作者 PBMC 归因 + 生物学纠偏", "~COVID+Age+Sex"],
            ["RA 自免外周血（CELLxGENE）*", "回顾性外部验证 3（预锁定）", "10x 3' v3 多批次", "108,717", "36", "作者 PBMC 归因 + 单核/B缺失", "~RA+Sex+Stage+Batch"],
            ["疫苗纵向 5' 54-ADT（GSE164378）§", "跨化学稀疏对照", "10x 5' + 54-ADT", "49,147", "8×2§", "纯54-ADT零RNA（85真阳性）", "~Day2 + Donor"],
            ["Stephenson 192-ADT（E-MTAB-10026）†", "盲态外部验证（时间戳锁定）", "10x 5' + 192-ADT", "214,362", "96", "192-ADT CanGate 与 CrossSite + S_insuff", "~COVID+Site+Sex+Age"],
            ["人类脊柱 IVDD 图谱（9队列）", "临床转化应用", "10x 3' / snRNA 髓核", "374,508", "54", "预锁定 GSE230809 + GSE153066", "~Deg+Age(+Sex)"],
            ["全部审计数据总计", "9 项研究 / 10 套队列", "5 种测序化学平台", "1,279,832", "340§", "4纯ADT + 3回顾外部 + 脊柱临床", "定理2精确守恒"],
        ],
        "footnote": "§供者去重说明：第 1 行（10x 3' 参考）与第 8 行（10x 5' Day 0/Day 2 疫苗）均源自 Hao 等 GSE164378 [23] 的同一批 8 名志愿者（P1–P8），10 行供者人次之和为 348，扣除重叠的 8 名志愿者后精确为 340 名去重供者（跨越 9 项独立人类研究；脊柱 9 队列为 27 发现 + 11 GSE230809 + 16 GSE153066 = 54 名独立供者）。*标记为预锁定回顾性外部验证队列，在 OpenKit 超参数锁定期间完全未触碰（第 7 行：Binvignat 等 JCI Insight 2024 [55]，CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b）。†标记为建模前时间戳锁定的盲态外部验证队列（v24 协议 SHA256 = ffca4b46...、v25 S_insuff 协议 SHA256 = 1a6f46ab...；纳入 Cambridge 与 Newcastle 共 96 名 ADT+ 基线供者，每供者上限 ≤2,500 细胞；GSE228597 因 100% 病例–批次共线性已于建模前排除）。协议第 3 节以 CrossSite（基于作者标签训练的 192-ADT 分类器）为主标签而第 5 节以 CanonicalGate（100% 纯抗体规则、零作者标签；两套一致率 68.55%）指定主终点，正文并列完整报告两套结果。全部 10 系统输入 SHA256 清单见附表 S45。"
    },
    "Table_2": {
        "title": "表 2. 全部 16 种统一对齐方法在九个高信号基准情景下的零缺失值（Zero-NaN）总评测计分板（按平均 FAR@10% 排序）。",
        "headers": ["方法名称", "方法架构", "平均 FAR@10%", "平均 FAR@20%", "平均 AURC", "BMMC 缺失16", "BMMC 完整10", "Wilk SeqWell", "GSE155 12供者", "Liu 46d AURC", "RA自然 AURC"],
        "rows": [
            ["OpenKit", "开放集三分解 CPU", "12.48%", "21.18%", "0.3952", "0.9%", "7.5%", "2.3%", "15.0%", "0.2788", "0.5639"],
            ["kNN Nbhd DE", "无参考 kNN 邻域", "12.66%", "20.80%", "0.3920", "0.4%", "7.0%", "4.0%", "17.0%", "0.2882", "0.5920"],
            ["scANVI OpenOOD", "GPU 深度开放集", "13.06%", "22.46%", "0.4016", "2.9%", "5.4%", "3.0%", "8.3%", "0.2780", "0.5756"],
            ["scANVI 1-Bin", "GPU 深度单箱未知", "14.09%", "23.33%", "0.4076", "7.5%", "5.4%", "3.7%", "11.3%", "0.2787", "0.5758"],
            ["scPoli Closed", "GPU 深度闭集", "14.59%", "24.28%", "0.4157", "5.3%", "7.6%", "1.0%", "20.0%", "0.2763", "0.5712"],
            ["scPoli 1-Bin", "GPU 深度单箱未知", "15.14%", "24.37%", "0.4209", "6.6%", "8.1%", "19.7%", "8.3%", "0.2769", "0.5709"],
            ["scPoli OpenOOD", "GPU 深度开放集", "15.79%", "25.38%", "0.4234", "3.6%", "7.5%", "5.3%", "31.3%", "0.2844", "0.5724"],
            ["Simple 1-Bin", "单箱未知三分解", "15.87%", "25.24%", "0.4237", "24.4%", "8.3%", "4.3%", "11.0%", "0.2740", "0.5715"],
            ["Harmony 3-Way", "闭集三分解", "16.26%", "25.81%", "0.4241", "4.5%", "8.0%", "9.3%", "30.3%", "0.2844", "0.5731"],
            ["CellTypist 3-Way", "闭集三分解", "16.68%", "26.80%", "0.4348", "14.1%", "10.2%", "6.0%", "28.7%", "0.2985", "0.5667"],
            ["Hard LogReg", "闭集三分解", "17.71%", "27.42%", "0.4346", "15.1%", "8.8%", "2.7%", "31.0%", "0.2726", "0.5730"],
            ["SingleR 3-Way", "闭集三分解", "18.61%", "28.35%", "0.4420", "15.0%", "4.4%", "6.7%", "38.7%", "0.2775", "0.5671"],
            ["scANVI Closed", "GPU 深度闭集", "18.91%", "28.24%", "0.4370", "14.5%", "8.8%", "3.0%", "37.3%", "0.2752", "0.5746"],
            ["Scanpy 3-Way", "闭集三分解", "19.26%", "28.56%", "0.4394", "13.4%", "11.4%", "11.0%", "30.0%", "0.2733", "0.5765"],
            ["OpenKit-Proto", "内部参考PCA原型", "20.55%", "28.52%", "0.4358", "11.2%", "9.4%", "10.3%", "10.7%", "0.3041", "0.6317"],
            ["全队列伪体 PB", "总效应视作状态内", "39.28%", "46.25%", "0.5630", "69.5%", "68.7%", "52.0%", "49.3%", "0.2877", "0.5790"],
        ],
        "footnote": "全部 16 种方法共享完全一致的全转录组 CP10K 输入、供者设计矩阵以及（全部 14 种参考锚定方法）统一的定理 2 三分解 EB-IUT 后端。“全队列伪体 PB”指直接将全队列伪体差异表达当作状态内变化处理。均值跨越 9 个高信号基准情景（附表 S32–S34；附图 S1A、S2）；稀疏信号对照 GSE164378（N_TruePos = 85/3,000）单独报告于图 6A 与附表 S24。"
    },
    "Table_3": {
        "title": "表 3. 预设 10% 与 20% 覆盖率下配对供者 / 删组刀切法 95% 置信区间对比（除 E-MTAB-10026 中上游预测固定之 GPU 行§外均为每块严格对称重跑；负值表示 OpenKit 更优）。",
        "headers": ["验证队列 / 情景（重抽样设计）", "对比基线方法", "ΔFAR@10%（95% CI，pp）", "ΔFAR@20%（95% CI，pp）", "ΔAURC（95% CI）", "胜出子集（AURC）"],
        "rows": [
            ["Wilk Seq-Well 13d（留一供者）", "Harmony 3-Way", "−7.00 [−36.25, +22.25]", "−9.00 [−57.59, +39.59]", "−0.0495 [−0.3074, +0.2084]", "12/13"],
            ["Wilk Seq-Well 13d（留一供者）", "CellTypist 3-Way", "−3.67 [−17.61, +10.27]", "−4.66 [−23.71, +14.39]", "−0.0253 [−0.1085, +0.0579]", "13/13"],
            ["Wilk Seq-Well 13d（留一供者）", "scPoli OpenOOD", "−3.00 [−23.22, +17.22]", "−5.83 [−41.39, +29.73]", "−0.0240 [−0.1970, +0.1490]", "11/13"],
            ["Wilk Seq-Well 13d（留一供者）", "全队列伪体 PB", "−49.67 [−127.52, +28.18]", "−40.83 [−119.01, +37.35]", "−0.2599 [−0.7720, +0.2522]", "13/13"],
            ["GSE155673 12d（留一供者）", "Harmony 3-Way", "−15.33 [−112.22, +81.56]", "−14.33 [−100.01, +71.35]", "−0.1134 [−0.6369, +0.4101]", "9/12"],
            ["GSE155673 12d（留一供者）", "CellTypist 3-Way", "−13.67 [−79.89, +52.55]", "−14.67 [−69.09, +39.75]", "−0.1156 [−0.4221, +0.1909]", "12/12"],
            ["GSE155673 12d（留一供者）", "scPoli OpenOOD", "−16.33 [−54.90, +22.24]", "−18.17 [−46.88, +10.54]", "−0.1072 [−0.2454, +0.0310]", "12/12"],
            ["GSE155673 12d（留一供者）", "scANVI OpenOOD", "+6.67 [−8.45, +21.79]", "+5.17 [−5.14, +15.48]", "+0.0220 [−0.0238, +0.0678]", "1/12"],
            ["Liu COVID 46d*（23×2供者块）", "CellTypist 3-Way†", "−1.00 [−8.09, +6.09]", "−2.16 [−16.87, +12.55]", "−0.0197 [−0.1119, +0.0725]", "17/23"],
            ["Liu COVID 46d*（23×2供者块）", "Harmony 3-Way", "0.00 [−3.12, +3.12]", "−1.16 [−6.91, +4.59]", "−0.0056 [−0.0231, +0.0119]", "19/23"],
            ["MARS-seq 66d*（22×3供者块）", "CellTypist 3-Way†", "0.00 [−12.21, +12.21]", "0.00 [−12.47, +12.47]", "−0.0267 [−0.2234, +0.1700]", "19/22"],
            ["RA 外周血 36d*（18×2供者块）", "Harmony 3-Way", "−0.33 [−21.18, +20.52]", "−3.83 [−15.85, +8.19]", "−0.0092 [−0.0453, +0.0269]", "17/18"],
            ["RA 外周血 36d*（18×2供者块）", "CellTypist 3-Way†", "+1.67 [−15.26, +18.60]", "−3.00 [−16.69, +10.69]", "−0.0028 [−0.0336, +0.0280]", "15/18"],
            ["纯39-ADT缺失（留一供者）", "Harmony 3-Way", "−7.39 [−46.35, +31.57]", "+0.18 [−28.53, +28.89]", "−0.0066 [−0.1495, +0.1363]", "10/12"],
            ["纯39-ADT缺失（留一供者）", "scPoli OpenOOD", "−5.28 [−43.55, +32.99]", "−2.82 [−18.61, +12.97]", "−0.0111 [−0.0918, +0.0696]", "10/12"],
            ["E-MTAB CanGate‡（纯抗体§5）", "scANVI OpenOOD§（上游预测固定）", "+1.33 [−4.55, +7.21]", "+1.00 [−3.68, +5.68]", "+0.0089 [−0.0065, +0.0243]", "0/21"],
            ["E-MTAB CanGate‡（纯抗体§5）", "scAdam 1-Bin§（上游预测固定）", "+7.33 [−3.33, +17.99]", "+6.00 [−2.16, +14.16]", "+0.0423 [+0.0045, +0.0801]", "0/21"],
            ["E-MTAB CanGate‡（纯抗体§5）", "OpenKit 1-Bin（每块重跑）", "+5.67 [−3.52, +14.86]", "+4.34 [−4.75, +13.43]", "+0.0250 [−0.0036, +0.0536]", "0/21"],
            ["E-MTAB CrossSite‡（§3）", "scANVI OpenOOD§（上游预测固定）", "+1.00 [−4.36, +6.36]", "0.00 [−3.55, +3.55]", "+0.0019 [−0.0033, +0.0071]", "0/21"],
            ["E-MTAB CrossSite‡（§3）", "scAdam 1-Bin§（上游预测固定）", "+5.33 [−4.15, +14.81]", "+1.34 [−3.53, +6.21]", "+0.0012 [−0.0212, +0.0236]", "9/21"],
            ["E-MTAB CrossSite‡（§3）", "OpenKit 1-Bin（每块重跑）", "+4.33 [−3.68, +12.34]", "+1.34 [−5.01, +7.69]", "+0.0019 [−0.0087, +0.0125]", "0/21"],
            ["E-MTAB CrossSite‡（§3）", "全队列伪体 PB", "+3.00 [−9.64, +15.64]", "−2.16 [−13.17, +8.85]", "−0.0196 [−0.0747, +0.0355]", "21/21"],
        ],
        "footnote": "*预锁定回顾性外部验证队列采用分层删组刀切法（Liu 46d 为 23×2 供者块，MARS-seq 66d 为 22×3 供者块，RA 36d 为 18×2 供者块）。†在回顾性外部队列中，CellTypist（majority_voting=True）、Harmony 与 OpenKit 均在每一刀切块内完全从零重跑（附表 S37–S39）。‡时间戳锁定盲态 E-MTAB-10026（96 供者、21 个中心×状态块；附表 S46–S47）：并列呈现纯抗体规则 CanonicalGate（协议§5）与 CrossSite（协议§3，两套一致率 68.55%）；所有对比强基线区间均跨越 ±2 pp 实用等效带。§GPU 深度对照（scANVI、scPoli、scAdam）复用全队列上游细胞预测、仅每块重算定理 2（非完全对称 GPU 重抽样），而 OpenKit、1-Bin、Closed 与 Harmony 均在每块内从零重跑迁移与聚类。"
    },
    "Table_4": {
        "title": "表 4. 纯 CPU 耗时拆分（一次性参考模型拟合 vs 后拟合查询扩展性）、定理 2 守恒审计与方法选型指南。",
        "headers": ["评测 / 运行阶段", "数据规模 / 设计公式", "耗时 / 守恒误差", "适用解释与方法边界"],
        "rows": [
            ["一次性参考模型拟合", "10,000 Liu 细胞 × 1,200 HVG", "9.36 s（每套参考仅拟合一次）", "拟合后可无限复用于任意查询队列（附表 S42）"],
            ["一次性参考模型拟合", "18,259 Hao PBMC × 1,200 HVG", "14.95 s（每套参考仅拟合一次）", "五头 LODO 温度校准与汇总 q98 阈值确定"],
            ["后拟合查询：5,000 细胞", "3k 基因, 46d (~COVID+Age+Sex)", "0.352 s | β 误差 = 5.55 × 10⁻¹⁶", "迁移 + OOD 门控 + 聚类 + 定理 2 EB-IUT"],
            ["后拟合查询：20,000 细胞", "3k 基因, 46d (~COVID+Age+Sex)", "1.217 s | β 误差 = 7.77 × 10⁻¹⁶", "单节点 CPU（供者误差 5.77 × 10⁻¹⁵）"],
            ["后拟合查询：40,000 细胞", "3k 基因, 46d (~COVID+Age+Sex)", "2.322 s | β 误差 = 8.88 × 10⁻¹⁶", "严格线性 O(N)（斜率 0.59 秒/万细胞）"],
            ["后拟合查询：80,000 细胞", "3k 基因, 46d (~COVID+Age+Sex)", "4.693 s | β 误差 = 1.55 × 10⁻¹⁵", "零 GPU 依赖（供者误差 2.22 × 10⁻¹⁴）"],
            ["纵向配对设计守恒验证", "49.1k 细胞, 8×2 (~Day2+Donor)", "β 误差 = 1.85 × 10⁻¹⁵ | 0 调用", "稀疏信号（85 TP）：依据 FDR 决策而非强行前10%"],
            ["脊柱 IVDD 协变量守恒验证", "GSE230 (~Deg+Age) / GSE153 (+Sex)", "β 误差 = 6.99 × 10⁻¹⁵ / 1.24 × 10⁻¹⁴", "校正年龄/性别；n ≤ 16 时审慎界定为探索性候选"],
            ["谱系缺失或跨平台偏移", "BMMC、Seq-Well、MARS-seq、RA", "OpenKit 距离门控 0.00%–1.65%", "首选 OpenKit（同平台有 GPU 可对照 scANVI OpenOOD）"],
            ["完备同平台参考 / 无参考", "BMMC Comp10 / 无图谱探索", "Comp10 0.361 / kNN 0.3920", "完备参考持平；kNN 无具名精确三分解恒等式"],
        ],
        "footnote": "全部 CPU 耗时测试在单节点常规 CPU 核上使用冻结版本 openkit-sc v2.0.0（SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29；附表 S41–S42、S45）完成，零 GPU 依赖。"
    },
    "Table_5": {
        "title": "表 5. 冻结核心代码 openkit-sc v2.0.0 逐行核对参数规范、详尽十系统输入哈希清单及统计 IUT 与评测真值界限对照表。",
        "headers": ["算法模块 / 协议层级", "冻结代码位置", "精确参数与算法实现规范", "审计核验与方法边界"],
        "rows": [
            ["五头校准迁移集成（G1–G5）", "transfer.py:87–245", "G1 未中心化行L2余弦；G2 数据集内按基因列(axis=0)跨细胞z-score([-8,8])后行L2余弦；G3 列z球面PCA L2逻辑回归(C=2.0, ≤40 PCs)；G4 列z球面PCA双层MLP(64,32, α=0.01, ≤80轮)；G5 参考标准化PCA逻辑回归(C=0.5, ≤1.5万均衡细胞)", "min(n_ref_d, 4) 折供者外 NLL 温度校准 T_g；w_ref = clip((agree−0.55)/0.30, 0, 1)×0.20"],
            ["球面 OOD 距离门控", "transfer.py:235–364", "d_cos = 0.5(1−cos_PCA) + 0.5(1−cos_G2)；汇总供者外 98 百分位 q_ref；尾部倍率 z_ref = max((q_ref−m_ref)/MAD_ref, 2.0)", "高置信查询锚点 A={max p_ens≥0.70}，|A|≥200 且开启重中心化时 τ_query = max(q_ref, m_anc+z_ref·MAD_anc)；全体查询联合 OOD：d_cos>τ_query 或 max p_ens<0.55"],
            ["组盲供者和谐化 OOD 亚群", "pipeline.py:28–76", "触发门槛 min_ood_cells = 100；取 OOD 内前 min(800, G) 高离散基因；TruncatedSVD n_pc = min(15, n_ood−1, n_hvg−1)；供者 Harmony（8轮）", "nc = min(4, max(1, n_ood // 200)) 经 MiniBatchKMeans（n_init=5, batch=2048）划分；OOD < 100 细胞时 K_open = K_ref"],
            ["双臂支持判定与尺度归一", "inference.py:320–466", "S_shared 需双臂总细胞权重 ≥ 10.0 且每臂至少 min(2, n_arm_d) 名供者各贡献 ≥ 2.0 细胞；s_pool(g) = mean_d(e_d(g)) + 0.1", "供者级逐点恒等式 Y_d^tot = (e_d−E0)/s_pool ≡ Y_d^shift + Y_d^within + Y_d^unident；共用 OLS 投影 P_X = (X^T X)^+ X^T"],
            ["统计主导性交并检验（1× IUT）", "inference.py:482–523", "对配对供者线性对比 Y_wi ± Y_sh（及 Y_wi ± Y_unid）检验严格 1× 幅度主导 |β_within| > max(|β_shift|, |β_unident|)", "活跃基因（mean e_d > 0.05）上经 Smyth EB 调节 t 直接计算 p_dom,within = clip(2·min(p_w,pos, p_w,neg), 0, 1) 并行 BH-FDR（无额外外层 max 步）"],
            ["评测参考真值标注器", "inference.py:730–745", "独立评测裕度（mag_thresh = 0.15）：Comp/Within 需 ≥ 0.15 且 > 1.5× 其余项；Unident 需 ≥ 0.15 且 > 1.25×；Null 均 < 0.075", "严格区分于统计推断内部的 1× IUT，避免方法设计与评测真值循环"],
            ["并列安全风险–覆盖与零调用", "inference.py:805–878", "按置信度稳定 mergesort 降序，相同得分块取精确块均值；5%–100% 覆盖 40 网格梯形积分 AURC", "当 FDR ≤ 0.05/0.10 检出 N_Called = 0 时，经验 FAR 明确记为 N/A（绝不绘于 0%）"],
            ["详尽输入哈希与复现边界", "附表 S45；S37–S39", "单线程 BLAS（1/1/1/1）：随包真实骨髓 Fold A 核验样本实测数组级逐比特一致（d_cos 与 p_ens max|diff|=0.0）；锁定 Wilk seed=42 复跑实测指标逐比特一致（FAR_cov10 max|diff|=0.0）；40 行附表 S45 区分 Public_Raw_Input 与 Processed_Analysis_Object", "历史 16 方法全套基准未在单线程下重跑；回顾及盲态刀切法在每块内从零重跑 OpenKit 与 Harmony"],
        ],
        "footnote": "表内全部技术参数均逐行核对自冻结版本 openkit_sc v2.0.0 核心源码（transfer.py、inference.py、pipeline.py、baselines.py；复合 SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29）与详尽 10 系统输入清单（附表 S45），随包存档于 reproducibility_final/。"
    },
}

SECTIONS_ZH = [
    (
        "研究背景（Background）",
        [
            (
                None,
                "多供者单细胞 RNA 测序（scRNA-seq）实现了跨越数十至数百例人类个体的病例–对照转录组解析 [1–4]，但几乎每项队列研究均面临"
                "核心推断歧义：当基因在全组织或伪体水平呈现差异时，该信号究竟源于细胞状态内部固有转录调控、细胞类型比例偏移引起的"
                "组成混杂假象，还是源于缺乏某一组足够供者支持的不可辨识状态贡献？[5–8]。经典供者水平伪体差异表达工具（DESeq2、edgeR、"
                "limma-voom、muscat）有效抑制了细胞级伪重复 [5, 9–13]，但若将全队列伪体对比直接视作状态内差异表达，则必然混叠组成与状态内"
                "效应 [6, 14]。另一方面，差异丰度方法（scCODA、Milo、miloDE、DAseq、MELD、sccomp）擅长检验比例或局部 kNN 邻域丰度变化 [15–20]，"
                "却无法在任意临床协变量下输出跨越具名细胞谱系严格代数守恒的供者水平三分解恒等式。"
            ),
            (
                None,
                "常规分析通常依赖健康参考图谱标签迁移（Seurat、Harmony、Scanpy ingest、SingleR、CellTypist、Symphony、Azimuth、scArches、"
                "scANVI、scPoli 以及新近开放集未知细胞识别框架如 scAdam/scParadise [21–31, 69]）后再行分层伪体差异分析。然而真实临床组织普遍打破闭集假设 [32–34]："
                "患病组织常含健康图谱未建模的粒细胞、血小板、红细胞、恶性浆细胞或病理新发间质亚群 [35–39]，闭集强制吸收会将谱系标志基因污染注入接收参考状态。"
                "即便像 scAdam [69] 这样的现代未知细胞分类器也止步于单细胞注释层面，尚未解决不完备双组支持下的供者级基因归因问题。现有开放集方案受限于"
                "三项结构瓶颈：（1）经典二分法 Kitagawa–Oaxaca–Blinder 分解 [43–45] 在状态缺乏双组足够供者支持时仍强行分摊不可辨识对比；"
                "（2）将拒识细胞合并进单一“Unknown”箱体会在箱内重新制造剧烈组成混杂；（3）跨平台偏移（10x 3' 至 Seq-Well、MARS-seq、10x 5' 或"
                "多批次临床血液）扭曲参考 PCA 空间欧氏距离，诱发距离门控大面积饱和 [40–42]。此外，临床队列普遍伴随年龄、性别、批次或纵向配对混杂，"
                "事后拼凑未校正估计会破坏守恒 [38, 46–48]，而仅在 RNA 衍生标签上评测易引发循环论证风险 [49–51]。"
            ),
            (
                None,
                "本文提出开放集三分解归因框架 OpenKit（openkit-sc），旨在为多供者单细胞差异表达建立显式可识别性边界。框架整合全转录组 CP10K 归一化、显式分离“任一组支持不足”状态（S_insuff）、"
                "含数据集内列标准化球面余弦距离门控与可选锚点重中心化的五头供者外校准迁移集成（G1–G5）、组盲供者和谐化多簇 OOD 亚群细分"
                "（≤ 15 PCs，零细胞丢弃），以及任意线性协变量设计下的精确三分解守恒恒等式（定理 1–2），并联合 Smyth 经验贝叶斯调节 t [52] 与 Berger 双侧 1× 交并主导性检验"
                "（IUT）[53]。因为共用线性投影下的精确守恒属于内部估计量恒等式而非生物学正确性的独立证明，我们在涵盖 9 项独立人类研究（10 套测序队列、扣除 GSE164378 3'/5' 重叠志愿者 P1–P8 后共 340 名去重供者）、"
                "1,279,832 个质控细胞的评测体系中，将 OpenKit 与 15 种 CPU/GPU 统一对齐方法（含未校准参考 PCA 原型消融基线 OpenKit-Proto）——并在盲态 96 供者 192-ADT 队列 [48] 上额外对比 "
                "scAdam [69]——展开系统验证，客观界定其优势区间与实证适用边界（表 1；完整实现参数见表 5）。"
            ),
        ],
    ),
    (
        "研究结果（Results）",
        [
            (
                "开放集三分解架构、S_insuff 显式隔离与锁定单线程五种子同模型 2×2 消融",
                "OpenKit 执行四阶段流程，输入为供者标注的健康参考图谱（K_ref 状态，零疾病标签）与配对任意供者设计矩阵 X = [1, cond, Z] 的多供者查询队列"
                "（图 1A；逐行核对参数见表 5）。阶段 1 在筛选 H = 1,200 共享高变基因前依据全转录组总 UMI 计算全转录组 CP10K。阶段 2 通过五头供者外温度校准集成对查询"
                "细胞评分：G1 未中心化行 L2 归一余弦质心；G2 数据集内按基因列（跨细胞，axis = 0，截断 [−8, 8]）z-score 标准化后的行 L2 余弦质心；G3 与 G4 为基于数据集内"
                "按基因列 z-score 表达的球面 PCA（≤ 40 PCs）L2 逻辑回归与双层 MLP；G5 为参考标准化 PCA L2 逻辑回归，按 G1–G4 与 G5 的组盲一致度自适应融合权重 w_ref。"
                "球面余弦距离 d_cos 联合球面 PCA 与 G2 余弦距离，对照供者外汇总 98 百分位参考阈值 q_ref，并在高置信查询锚点集（max p_ens ≥ 0.70 且 |A| ≥ 200）上经 "
                "τ_query = max(q_ref, m_anc + z_ref · MAD_anc) 重中心化；全体查询联合 OOD 标记所有满足 d_cos > τ_query 或 max p_ens < 0.55 的查询细胞。阶段 3 在 "
                "N_ood ≥ 100 时对 OOD 细胞取前 ≤ 800 离散基因、≤ 15 PCs 经供者 Harmony 细分出 k_ood = min(4, max(1, floor(N_ood/200))) 个亚群（零细胞删除），并将所有状态"
                "依双臂供者权重划分为共享支持集 S_shared（双组均总权重 ≥ 10 且 ≥ min(2, n_arm) 供者各贡献 ≥ 2 细胞）与 S_insuff。阶段 4 应用定理 1–2 得到满足机器精度"
                "守恒的协变量校正估计 β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff)（≤ 1.24 × 10⁻¹⁴；附图 S1B），并联合 Smyth EB-t [52] 与 Berger 1× IUT [53] 完成主导分类。"
            ),
            (
                None,
                "图 1B 以直观示意阐明了病例独现新发状态时为何必须引入第三项 S_insuff：当新发状态 S3* 仅出现于病例组而对照组缺失均值时，经典二分法 "
                "Kitagawa–Oaxaca–Blinder 强行将总差异（+2.0）依锚点泄漏至虚假的组成偏移与状态内变化项（图中以示例分摊 +1.0 / +1.0 示意），而 OpenKit "
                "三分解恒等式将 S3* 精准隔离至 β̂_unident（S_insuff），保持 β̂_shift = β̂_within = 0 并干净弃权。实证方面，在人类骨髓 CITE-seq（BMMC "
                "GSE194122；90,261 细胞、9 供者、正交 134-ADT 真值）[54] 的 CaseOnly_EmergentState 缺失情景下，显式隔离 S_insuff 使全部 7 种迁移架构在 "
                "20% 覆盖下的不可辨识误归因率一致下降（Harmony 16.5% → 11.7%，CellTypist 15.8% → 10.8%，Scanpy 15.0% → 10.1%，Simple 1-Bin 17.6% → 12.7%，"
                "OpenKit 直接腰斩：14.3% → 7.0%；图 1C；附表 S1；注：同一 4 情景在单线程统一 t_dom 四方法复核中为 2W_Forced 13.6% → OpenKit_3Way 6.8%，见附表 S55）。"
            ),
            (
                None,
                "为彻底消除跨模型家族混杂并评估多种子稳定性，我们在确定性单线程执行环境下（详见研究方法与附表 S45），于同一套已拟合 OpenKitTransferModel 内系统评测四项 2×2 因子组合（锚点重中心化 enable_anchor_recenter ∈ {False, True} × OOD 路由 ∈ {1-Bin_Unknown, MultiCluster_OOD}）加一项无 OOD 闭集参照（Closed_NoOOD），覆盖全部 30 个 BMMC 组合（图 1D；附表 S43）以及跨平台 Wilk Seq-Well 与 GSE155673 的五个随机种子（{42, 101, 202, "
                "303, 404}；图 1E；附表 S44）。在完全相同的五头模型内，单线程锁定 BMMC 16 缺失组合（Fold A / Fold B FAR@10%；图 1D）显示：闭集无 OOD 路由误差高达 "
                "30.1% / 0.2%（两折均值 15.1%，AURC 0.4137）；汇入单箱 1-Bin Unknown 因混叠缺失髓系与 B 细胞令误差剧烈恶化至 44.0% / 5.3%（锚点关，均值 24.6%）与 "
                "44.2% / 5.0%（锚点开，均值 24.6%，AURC 0.5028）；而供者和谐化多簇 OOD 亚群直接将误差压低至 1.0% / 0.2%（锚点关，均值 0.56%）与 0.5% / 0.2%（锚点开 = "
                "完整 OpenKit，两折均值 0.31%，AURC 0.3164）——与多线程 BLAS 评测一致（Fold A 由 43.2%–43.7% 骤降至 1.2%–1.5%；图 2C；附表 S4）。"
                "将 Wilk Seq-Well 全部五个随机种子以配对连线直接绘于图 1E（附表 S44）清晰呈现了锚点重中心化的收益与权衡：开启锚点在 5/5 种子中一致将球面距离门控触发降低 "
                "13.0 倍（23.10 ± 0.22% → 1.77 ± 0.18%，区别于相较内部原型 OpenKit-Proto 73.50% 的 44 倍总降幅）、将全体查询细胞联合 OOD 标记比例降低逾半（27.29 ± 0.21% → "
                "12.22 ± 0.55%），并使单箱 1-Bin FAR@10% 在 5/5 种子一致改善（7.53 ± 0.56% → 4.87 ± 0.51%，AURC 0.439 → 0.382）；然而在多簇分支中，开启锚点在 5/5 种子"
                "一致令 Seq-Well FAR@10% 由 1.27 ± 0.28%（AURC 0.364）升至 2.87 ± 0.61%（AURC 0.378），表明锚点重中心化有效缓解距离门控过度触发，但最终基因归因收益取决于"
                "具体队列与下游路由。在同平台 GSE155673（五种子均值；附表 S44）中，OOD 门控将闭集误差降低逾半（自然缺失 30.8% → 12.9%；多谱系缺失 34.4% → 12.8%），开启锚点"
                "在多簇自然缺失上小幅改善（14.1% → 12.9%，AURC 0.373 → 0.369）并在多谱系缺失上 FAR@10% 持平（12.9% vs 12.8%；AURC 0.381 vs 0.388）。在 BMMC 20 次均衡 4v4 全局零假设置换（60,000 检验；"
                "附图 S1C；附表 S3）中，状态内边际 p_within < 0.05 贴合名义 5%（4.91% ± 0.70% SEM），总对比（5.95%）与组成项（6.67%）略显有限样本离散，Berger 1× IUT 保守"
                "（0.65% ± 0.22%），名义 BH FDR ≤ 0.05/0.10 下假发现率为 0.00%。为进一步评估存在真实细胞组成偏移与病例单臂 S_insuff 偏移时的误归因风险，我们在真实 96 供者 E-MTAB-10026 比例与协变量（~COVID+Site+Sex+Age_z）上开展了 20 次已知注入标签的半合成误归因压力测试（80% 未注入 δ_within ≡ 0 基因 + 20% 1.45× 状态内注入基因；附表 S56；需明确说明：在 CD14_Mono 生成机制下每次注入的 600 个基因中有 33–52 个未达 IUT 严格主导定义，且全队列伪体 Whole_PB 检验的是总表达差异而非状态内主导性，将其调用视作状态内变化产生的是误归因而非证明其对总差异目标的 FDR 失控）：在病例单臂 Plasmablast 下，OpenKit 未注入调用占比 0.37%（1.9 次/轮，注入检出率 83.67%），与最接近弃权基线 2W_Shared2IUT（0.51% / 84.48%）相近，而 Whole_PB 若视作状态内调用产生 6.46%（39.8 次/轮）未注入误归因；在主谱系病例单臂 CD14_Mono 下，OpenKit 与 2W_Shared2IUT 在全部 20 次重复中均观察到 0 个未注入基因被调用（0.00% 对 Whole_PB 34.12% / 271.9 次/轮），对应注入信号检出率分别为 32.07% 与 47.67%。全文严格区分名义 BH 阈值与相对参考归因标签计算的经验 FAR。"
            ),
            (
                "人类骨髓按外折分层的受控多供者谱系缺失与同标尺完备参考对照",
                "在 BMMC GSE194122 上，细胞真值完全基于 134 种表面蛋白抗体（ADT CLR）定义，而所有 16 种方法仅见 RNA 计数并在跨中心未见供者外折上"
                "评测（Fold A：测试供者 D6–D9；Fold B：测试供者 D2–D5）[54]。在 Fold A 同时省略髓系与 B 细胞（n = 4,515 未见细胞；图 2A–B）时，"
                "OpenKit 将 78.5% 的缺失 B*（n = 419）路由至 OOD_3，66.7% 的缺失 Myeloid*（n = 1,576）路由至 OOD_1（50.8%）+ OOD_4（15.9%），"
                "同时保持红系（92.7%，n = 468）、HSPC（92.1%，n = 491）与 NK（85.0%，n = 401）的高对角纯度；缺乏表面 CD4/CD8 蛋白时 RNA 高度重叠的"
                "初始 CD4 T（n = 924，42.2%）与 CD8 T（n = 236，43.2%）安全隔离至 OOD_2，避免污染分化态 T 细胞区室。"
            ),
            (
                None,
                "将受控缺失情景（图 2C；16 组合）与完备参考情景（图 2E；10 组合）以完全相同的 FAR@10% 指标、0–50% 横轴标尺与 10 方法排序上下对齐展示，"
                "清晰揭示了开放集亚群细分的适用边界（附表 S4–S5）。在跨中心偏移显著的 Fold A 缺失情景中（图 2C），OpenKit 取得 1.5% FAR@10%（AURC 0.3636），"
                "显著低于同批 RTX 5090 GPU scANVI OpenOOD（5.7%，3.8×）、GPU scPoli OpenOOD（7.2%，4.8×）、Harmony 三分解（8.7%）、scPoli Closed（10.5%）、"
                "OpenKit-Proto（16.9%）、CellTypist（27.8%）、scANVI Closed（28.3%）、SingleR（29.6%）、Simple 1-Bin（43.2%）与全队列伪体 PB（68.3%）；在偏移较轻的 Fold B 上，"
                "现代方法均逼近零误报（0.1%–0.6%，OpenKit 0.3% CPU / 0.1% GPU），而 Simple 1-Bin（5.5%）、OpenKit-Proto（5.4%）与伪体 PB（70.7%）仍失效；跨 10%–50% 全覆盖区间"
                "OpenKit 在两折均处于参考锚定方法最低风险轨迹（图 2D）。在零缺失完备参考的描述性对照中（图 2E；未预设非劣效边界），OpenKit（Fold A 10.7% / "
                "Fold B 4.3%，均值 7.5%，AURC 0.361）与 scPoli OpenOOD（10.7% / 4.3%）、scPoli Closed（10.8% / 4.4%）、Harmony（11.7% / 4.3%）及 CellTypist（9.1% / 11.3%）"
                "表现相当，而 SingleR（4.3% / 4.5%，AURC 0.351）与 scANVI OpenOOD（4.7% / 6.2%，AURC 0.351）取得略低的描述性完备参考误归因率——表明 OpenKit 的核心优势在于"
                "应对参考不完备与跨平台偏移，而非在完备同平台图谱上取代专用闭集映射器。"
            ),
            (
                "锚点重中心化球面门控抑制五组跨平台距离门控饱和与自然缺失归因",
                "将 10x 3' 健康 PBMC 参考（Hao 等，8 白细胞状态）[23] 迁移至 Wilk Seq-Well 微孔 COVID-19 队列（GSE150728；44,721 细胞、13 供者；"
                "作者注释参考归因）[35] 时，2×2 共用坐标 UMAP 网格（图 3A；分层 18,344 细胞展示缓存保留 100% 稀有及未建模谱系，标题标注全部 44,721 细胞精确触发率；"
                "OpenKit 联合 OOD 格严格按精确门控来源区分距离门控已建模细胞 [深蓝，n = 149]、仅置信度门控已建模细胞 [天蓝，n = 1,191] 与未建模谱系 [橙]）清晰区分了"
                "距离门控饱和与置信度门控机制：内部原型 OpenKit-Proto 距离门控淹没 73.5% 的细胞（全体查询联合 OOD 76.1%），而 OpenKit 锚点重中心化球面门控将距离触发压低 44 倍至 "
                "1.65%（全体查询联合 OOD 12.1%；其中同模型锚点重中心化单独贡献 13 倍降幅，见图 1E 与附表 S44）。在全部五组跨平台迁移中（图 3B；附表 S6），距离门控触发均大幅锐降："
                "Seq-Well 73.50% → 1.65%、多批次 RA 外周血 52.00% → 1.49%、10x 5' Liu COVID 39.31% → 0.21%、板式 MARS-seq 20.46% → 0.00% 及纵向 5' 疫苗 3.27% → 0.61%。"
                "并列展示全体查询联合 OOD 透明呈现了两套机制：联合 OOD 在 Seq-Well（76.10% → 12.09%）、RA（64.59% → 27.52%）与 Liu 5'（44.80% → 19.96%）显著下降，而在稀疏板式 "
                "MARS-seq 骨髓瘤中联合 OOD 由 54.95% 升至 71.61%，源于后验置信度阈值（max p_ens < 0.55）将恶性浆细胞与低 UMI 细胞路由至 OOD 亚群并令 AURC 由 0.0581 改善至 "
                "0.0395。在 Wilk Seq-Well 中，全部 4 个未建模谱系（RBC* 62.4%、Platelet* 38.3%、Granulocyte* 35.7%、γδ T* 21.2%）严格占据 OpenKit OOD 富集前四位（图 3C；附表 S7）。"
            ),
            (
                None,
                "在自然缺失队列预设 10% 与 20% 覆盖率的分栏留一供者刀切法森林图中（图 3D；表 3；附表 S8–S13），OpenKit 在 Wilk 44,721 Seq-Well（AuthorCoarse13）"
                "取得 2.33% FAR@10% 与 15.17% FAR@20%（AURC 0.3745），优于 Harmony（9.33% / 24.17%，12/13 胜）、Scanpy（11.00% / 24.67%，12/13）、CellTypist（6.00% / "
                "19.83%，13/13）、GPU scPoli OpenOOD（5.33% / 21.00%，11/13）、OpenKit-Proto（10.33% / 25.00%）与全队列伪体 PB（52.00% / 56.00%，13/13），并与 GPU scANVI "
                "OpenOOD（3.00% / 15.00%）及 scPoli Closed（1.00% / 13.00%）处于同一顶尖梯队；MarkerExcluded（4.23% vs Harmony 13.38%）与 AuthorFine20（3.0% vs 32.7% "
                "Harmony；附图 S4B）验证一致。在 12 供者 GSE155673（10x 3' COVID-19）[36] 上，OpenKit 取得 15.00% FAR@10% 与 24.00% FAR@20%（AURC 0.376），领先 "
                "Harmony（30.33%，9/12）、CellTypist（28.67%，12/12）、GPU scPoli OpenOOD（31.33%，12/12）与伪体 PB（49.33%，12/12），而 GPU scANVI OpenOOD 在该同平台 "
                "10x 3' 队列上取得更低点估计（8.33%，Δ = +6.67 pp，95% CI [−8.45, +21.79]）。将 10% 与 20% 覆盖分列于两个 [−60, +32] pp 宽幅森林图后，8 组对比中有 6 组完整不截断，"
                "其余截断区间以开口箭头（←/→）并内联精确上下界明示（完整区间见表 3）。"
            ),
            (
                "三大预锁定回顾性外部临床队列验证（148 名供者）与严格对称刀切法复审",
                "基于冻结版 openkit-sc，我们在三个未参与调参的大型临床队列（288,587 细胞、148 供者；作者注释参考归因；图 4A、C–D；附表 S14–S23、"
                "S37–S39）开展了预锁定回顾性外部验证。在回顾性外部队列 1（MARS-seq 66d 多发性骨髓瘤，由 10x 3' BMMC 迁移）[37] 中，OpenKit 在完备 7 谱系参考下以 "
                "0.00% FAR 检出 613 个 FDR ≤ 0.05 基因（AURC 0.0395），优于 GPU scPoli OpenOOD（0.0873，152 调用）、CellTypist（0.0662，0 调用）、OpenKit-Proto（0.0581）、"
                "GPU scANVI OpenOOD（0.0549，1 调用）、SingleR（0.0435）与 Harmony（0.0412）；在 B 谱系缺失压力测试下（附图 S4A），OpenKit 保持 0.00% FAR "
                "与 834 个 FDR ≤ 0.05 检出（AURC 0.0395，优于 CellTypist 0.0577 与 scANVI OpenOOD 0.1003；该强状态内对比中闭集 Harmony [0.0340] 与伪体 PB [0.0327] AURC 更低）。"
                "在回顾性外部队列 3（多批次 RA 自免外周血 36d，~RA + sex + stage + batch）[55] 中，OpenKit 在自然参考（0.5639，领先 CellTypist 0.5667、Harmony 0.5731、"
                "scANVI OpenOOD 0.5756、kNN Nbhd DE 0.5920 与 OpenKit-Proto 0.6317）与单核+B 缺失（0.5635）双情景位居 16 方法第 1 名。"
            ),
            (
                None,
                "在回顾性外部队列 2（Liu 10x 5' v1 COVID-19，46 供者，~COVID + age + sex）[46] 中，OpenKit 显著改善 FDR ≤ 0.05 误归因控制并伴随明确"
                "召回率权衡（图 4C–D；附表 S17–S20）：相较全队列伪体 PB（24.8% 经验 FAR，1,323 次调用中含 328 假阳性，召回率 81.4%），OpenKit 将 "
                "FDR ≤ 0.05 误归因率降低逾两倍至 11.5%，对应召回率 64.2%（确认 785 个状态内 DE 基因；图 4C），拦截了 68.9%（226/328）的全队列伪体假阳性调用，"
                "包括 100%（8/8）纯组成偏移基因（NRGN、TPM4、LST1、CUX1、LYN、UNC119、MPP1、FAM110A；图 4D），且未建模粒细胞（36.2%）与血小板（36.0%）位居 OpenKit OOD "
                "富集前二（附表 S18）。尤为关键的是，在全部三个回顾性外部队列中对 CellTypist（majority_voting=True）、Harmony 与 OpenKit 均在每一删组块内从零重跑的"
                "严格对称刀切法复审表明（23×2d Liu、22×3d MARS-seq、18×2d RA；图 4A；附图 S3A；表 3；附表 S37–S39），纳入 CellTypist 过聚类方差后，尽管 OpenKit "
                "保持一致的方向性点估计与多数块胜出（Liu vs CellTypist ΔAURC = −0.0197，17/23；MARS-seq vs CellTypist −0.0267，19/22；RA vs Harmony −0.0092，17/18），"
                "全部严格对称单队列 95% CI 均跨越 0。"
            ),
            (
                "正交零 RNA 表面蛋白审计、盲态 96 供者 192-ADT 外部验证与稀疏信号纵向对照",
                "为杜绝 RNA 标志基因循环性，我们在 BMMC 134-ADT 之外进一步评测了三项 100% 零 RNA 参与的表面蛋白（ADT）基准（图 4A–B、图 6A、附图 S3B、S5；"
                "附表 S24–S27、S40、S46–S50）。第一，在 GSE155673（39-ADT，12 供者，MarkerExcluded 基因集；图 4B）中，真实多谱系缺失（Omit Mono+B+PB）下 OpenKit "
                "取得 16.55% FAR@10%，优于 Harmony 三分解（23.94%，10/12 AURC 胜）、CellTypist（24.65%，11/12）、GPU scPoli OpenOOD（21.83%，10/12）、scANVI Closed"
                "（25.35%）与全队列伪体 PB（28.17%），而同平台 GPU scANVI OpenOOD 以 13.03% 领先（图 4B 中均已直接在柱顶明示）。相反，在缺乏 CD41 与 CD235a 抗体的粗粒度 "
                "8 门控蛋白真值（Pure39ADT_Natural8Ref）下，所有开放集或邻域方法（OpenKit 31.3%、kNN 31.3%、scPoli OpenOOD 44.7%、scANVI OpenOOD 22.2%）均因"
                "粒度失配高于闭集 8 态分类器（Harmony 13.0%、scPoli Closed 9.5%）。"
            ),
            (
                None,
                "第二，为在具备全覆盖表面蛋白面板（涵盖 CD41 血小板、CD235ab 红细胞、CD34 造血干祖细胞及 Vα7.2 MAIT 细胞）的独立多供者自然缺失队列上正面检验泛化性能，"
                "我们按任何 RNA 模型运行前即已锁定的预设方案实施了盲态外部验证（详见研究方法与补充说明 S5）。建模前队列资格审查阶段，候选 ICI 心肌炎 "
                "PBMC 队列 GSE228597 [70] 因病例与对照呈现 100% 批次年份共线性而被提前剔除；Stephenson 等 E-MTAB-10026 [48] 中英国 Cambridge（36 COVID vs 11 Healthy）与 "
                "Newcastle（39 vs 10；剔除单臂 Sanger）两家双臂均衡中心通过审核，得到 96 名独立 ADT+ 基线供者（214,362 个 PBMC，组盲每供者上限 ≤ 2,500 细胞；精确协变量设计 "
                "~COVID + Site + Sex + Age_z，df = 91；12 态分辨率下含 0 个单臂 S_insuff 状态）。需要透明披露的是，事前锁定协议内部存在主终点口径分歧：第 3 节将 "
                "Pure192ADT_CrossSite_12State（仅输入 192-ADT 蛋白特征但以作者聚类为训练标签的跨中心分类器，含 482 个状态内 DE 与 92 个纯组成基因）列为主标签，而第 5 节指定 "
                "Pure192ADT_CanonicalGate_12State（唯一不依赖作者标签的 100% 纯抗体门控规则，含 547 个状态内 DE 基因）计算 ΔFAR@10% 主终点，两套标签细胞一致率为 68.55%。"
                "因此正文与图件完整并列报告两套真值结果（图 4A；附图 S5；表 3；附表 S46–S50）。OpenKit 在单线程纯 CPU 上仅耗时 32.6 秒完成全流程"
                "（拟合 7.5 秒 + 查询/OOD/归因 25.1 秒），远快于 RTX 5090 GPU 上运行的 NAR 2026 scAdam（52.3 秒，scParadise 1.2.0 [69]）、"
                "GPU scANVI（142.4 秒，慢 4.4 倍）与 GPU scPoli（1,715.4 秒，慢 52.6 倍；附图 S5D；附表 S46）。纯 192-ADT 零 RNA OOD 富集将未建模谱系严格排在前三位——"
                "Platelet_CD41*（42.4% 联合 / 23.4% 距离 OOD）、MAIT_Va72*（23.8%）与 HSPC_CD34*（23.2%），以及 RBC_CD235ab*（13.4%）——而已建模白细胞仅 1.1%–5.7%"
                "（总联合 OOD 7.39%；附图 S5A；附表 S48）。在具体蛋白核验生物学决策审计中（附表 S49–S50），全部三分解方法在 92 个纯组成偏移基因上实现 0/92（0.0%）零误报"
                "（对比全队列伪体 PB 26/92 = 28.3% 误判 CD3E、S100A8/9/12、VCAN、CD14）；在扩张 1.92 倍的未建模 Platelet_CD41（2.20% → 4.22%）标志基因 TPM4（全队列 "
                "log2FC = +0.78，血小板内部仅 +0.25，p = 0.17 不显著）上，闭集 Harmony 与伪体 PB 均误报为状态内 FDR ≤ 0.05 显著，而全部开放集方法干净弃权，同时 OpenKit、"
                "scANVI OpenOOD、scAdam 与 Harmony 均检出蛋白核验的 CD14_Mono 内部干扰素基因（IFI44L +2.37，p = 9.3 × 10⁻⁴；EPSTI1 +1.81，p = 3.0 × 10⁻⁶；scPoli 两者皆漏检）。"
                "然而尤为关键的是，在这套参考覆盖度超过 92% 的自然队列上，无论按哪套标签定义，OpenKit 均既未确立相对强基线的优势，也未确立 ±2.0 个百分点内的实用等效"
                "（附图 S5B–C；表 3；附表 S46–S47）：在纯抗体规则 CanonicalGate 下，OpenKit 的 FAR@10% 为 40.00%、校准 FDR ≤ 0.05 经验 FAR 为 48.36%，高于同模型 "
                "OpenKit 1-Bin（34.33% / 46.95%）、OpenKit Closed（35.00% / 46.52%）、Harmony（34.67% / 46.56%）、scANVI OpenOOD（38.67% / 48.09%，ΔFAR@10% = +1.33 pp "
                "[−4.55, +7.21]）与 scAdam 1-Bin（32.67% / 48.44%，ΔFAR@10% = +7.33 pp [−3.33, +17.99]；AURC 0.6031 对 0.6454，ΔAURC = +0.0423 [+0.0045, +0.0801]，注：GPU 上游预测未每块重训），但仍显著优于全队列 PB 的名义 BH FDR ≤ 0.05 经验误归因（57.01%）。在 CrossSite 下，"
                "强制前 10% 覆盖排序方向完全一致——OpenKit 43.00% 对 OpenKit 1-Bin 38.67%（+4.33 pp [−3.68, +12.34]）、scANVI OpenOOD 42.00%（+1.00 pp [−4.36, +6.36]）、"
                "scAdam 1-Bin 37.67%（+5.33 pp [−4.15, +14.81]）与 Harmony 39.33%——仅在校准 FDR ≤ 0.05 下 OpenKit 在 CrossSite（51.45% 对 scANVI 52.29%、Harmony 54.43%、"
                "全队列 PB 68.94%）与 Author18State（52.79%）处于最低，而在 CanonicalGate 下并非最低。此外须明确指出，在 E-MTAB-10026 的 21 块删组刀切法中，OpenKit、"
                "1-Bin、Closed 与 Harmony 均在每一块内从零重跑查询迁移与聚类，而 GPU scANVI、scPoli 与 scAdam 复用全队列细胞预测、仅每块重算定理 2（非完全对称 GPU 重抽样）。"
                "两套标签共同提示：在参考覆盖度 > 92% 且缺乏单臂状态的队列中，多簇 OOD 较同模型单桶或闭集更为费力且前 10% 误归因点估计更高。"
            ),
            (
                "独立真实人类队列上的三分解（S_insuff）vs 匹配两分解直接验证",
                _v25_sinsuff_paragraph_zh(),
            ),
            (
                None,
                "第三，我们审计了与 10x 3' 参考共享同一批 8 名志愿者（P1–P8）的跨化学 10x 5' 纵向配对疫苗 CITE-seq 队列（GSE164378 + 54-ADT，Day 0 vs Day 2，明确按非独立供体去重统计；49,147 质控细胞；"
                "配对设计 ~Day2 + Donor；图 6A、附图 S3B；附表 S24–S25、S40）[23]。个体配对 54-ADT 轨迹（附图 S3B）证实接种后 CD14 单核细胞温和收缩"
                "（27.1% → 19.2%），但 3,000 个表达基因中仅 85 个（2.8%）满足真实状态内差异标准。因此，强制任何方法调用前 10%（300 基因）在数学上必然锁定理论最低 "
                "FAR 下界 (300 − 85)/300 = 71.7%，实测 16 种方法均聚于 86.0%–87.0%（AURC 0.893–0.896；图 6A；附图 S2）。而在统计 FDR ≤ 0.10 决策准则下——"
                "图 6A 以独立顶部状态栏清晰区隔于 0% 纵轴基线——OpenKit、Harmony、scANVI OpenOOD 与 scPoli OpenOOD 均产生 0 次调用（经验 FAR 不可计算 / N/A；"
                "配对守恒误差 1.85 × 10⁻¹⁵），而全队列伪体 PB 触发 44 次调用且误归因率高达 63.6%。"
            ),
            (
                "人类椎间盘退变（IVDD）临床压力测试：内皮错判审计、复现边界与年龄混杂状态转移",
                "与 COVID-19 外周血（Liu，46 供者）及多发性骨髓瘤（MARS-seq，66 供者）中的阳性临床归因收益相呼应，我们将 OpenKit 置于 9 队列人类椎间盘退变髓核（NP）单细胞图谱上开展严苛临床压力测试（374,508 细胞、54 供者：7 个手术发现队列 253,686 细胞、27 供者，"
                "加外部尸体队列 GSE230809 [59,943 细胞、11 供者] 与外部手术队列 GSE153066 [60,879 细胞、16 供者]；图 5A–E；附表 S28–S31、S35–S36）"
                "[38, 47, 56–60]。直接从原始 UMI 矩阵核算各队列质控细胞中的 PECAM1⁺ 精确分母（图 5B 上；附表 S35）表明：尸体髓核 GSE230809 中原始 "
                "PECAM1⁺ 转录本检出极为稀疏（18/59,943 = 0.030%），显著低于手术发现图谱（10,731/253,686 = 4.23%）与手术验证队列 GSE153066"
                "（3,184/60,879 = 5.23%）。这一极低原始 PECAM1⁺ 检出率与未重中心化闭集迁移结果严重背离——后者将 GSE230809 中 84.43%（健康 3d）与 "
                "89.46%（退变 8d；供者均值 88.09%）的细胞指派为内皮细胞（图 5B 下）；OpenKit 锚点重中心化闭集集成单独即将其压降至 8.23%（4,932/59,943），"
                "完整开放集球面门控进一步降至 1.15%（687/59,943，80.68% 全体查询联合 OOD 路由至供者和谐化亚群，其具体细胞身份仍待独立核实），在 GSE153066 中为 "
                "0.43%（261/60,879，联合 OOD 23.29%）。"
            ),
            (
                None,
                "严守预设评估规范（研究方法；图 5C；附表 S31），GSE230809 上两项主要相关性增益终点均跨 0 且低于 +0.10 "
                "预设阈值（ΔR vs All-Cell = −0.0885 [−0.2058, +0.0953]；vs Conv. Log2 = −0.1367 [−0.2296, +0.0757]），正式启动 Track B 可靠性边界报道。"
                "精确供者年龄分布（图 5D 左；附表 S36）直指 GSE230809 未校正对比失稳根源：健康对照（21–27 岁）与退变病例（37–68 岁）存在长达 10 年的完全年龄断层。"
                "引入定理 2 年龄校正（~Deg + Age，守恒误差 6.99 × 10⁻¹⁵；图 5D 右）将名义 p_dom < 0.05 状态内基因由 804 降至 449（净降 −44.2%：其中 159 个保留、"
                "645 个随年龄校正消失、+290 个新晋显著；全基因组 FDR ≤ 0.05 为 0）。相比之下，GSE153066 供者年龄呈部分重叠（32–40 岁 vs 38–47 岁）且具备性别信息，"
                "校正 ~Deg + Age + Sex（守恒误差 1.24 × 10⁻¹⁴）使名义候选从 19 个增至 50 个（p_dom < 0.05）；排名前六的编码蛋白 HGNC 基因包括 NAB1（+0.43，p_dom = "
                "0.015）、AKIRIN1（+0.55）、DNAJB6（+0.73）、GSDMD（−0.54）、RRM2B（+0.37）与 AFF4（+0.55；图 5E），因 n = 16 下无基因通过全基因组 FDR ≤ 0.05，"
                "均明确界定为探索性假设生成候选。"
            ),
            (
                "跨情景总评、最坏遗憾、CPU 耗时拆分与统一诊断部署流",
                "汇总全部 9 个高信号基准与 16 种方法（表 2；附图 S1A、S2；附表 S32–S34），OpenKit 在全部 14 种参考锚定方法中取得最低九情景平均 FAR@10%"
                "（12.48%，优于 GPU scANVI OpenOOD 13.06%、scPoli Closed 14.59%、scPoli OpenOOD 15.79%、Simple 1-Bin 15.87%、Harmony 16.26%、CellTypist 16.68%、"
                "OpenKit-Proto 20.55% 与全队列伪体 PB 39.28%），并以温和幅度（0.18 pp）领先无参考 kNN 邻域 DE（12.66%）；后者在平均 FAR@20%（20.80% vs 21.18%）与平均 AURC"
                "（0.3920 vs 0.3952）点估计上略占优。尤为关键的是，OpenKit 在全部 14 种参考锚定方法中 AURC 居首、在真实多批次临床外周血全面反超 kNN（RA 36d "
                "0.5639 vs 0.5920；Liu 46d 0.2788 vs 0.2882），并取得全部参考锚定方法最低最坏情景 FAR@10% 遗憾值（14.1 pp 对 scANVI OpenOOD 20.1 pp、Harmony "
                "22.0 pp、scPoli OpenOOD 23.0 pp 与全队列伪体 PB 69.1 pp；图 6B）。"
            ),
            (
                None,
                "将一次性参考模型拟合与后拟合查询归因耗时清晰拆分报告（图 6C；表 4；附表 S41–S42）：一次性 LODO 参考校准在 10,000 个 Liu 细胞上耗时 9.36 秒、"
                "在 18,259 个 Hao PBMC 细胞上耗时 14.95 秒（1,200 HVGs）且可无限复用；后拟合查询归因在纯 CPU 上呈严格线性 O(N) 扩展，从 5k 细胞 0.352 秒增至 "
                "80,000 细胞仅需 4.693 秒（0.59 秒/万细胞，守恒误差 ≤ 1.55 × 10⁻¹⁵）。图 6D 给出统一高度的四阶段 openkit_decompose_anndata() 临床部署工作流："
                "阶段 2 并不将固定 OOD 比例视作参考完备的绝对证明，而是系统核查参考覆盖度、球面/置信度门控触发与双臂供者支持度，随后汇聚进入单一统一的定理 2 "
                "EB-IUT 引擎并输出三分解临床归因报告。"
            ),
        ],
    ),
    (
        "讨论（Discussion）",
        [
            (
                "机理实证：S_insuff 显式隔离、多簇 OOD 亚群细分与锚点重中心化的适用边界",
                "单线程锁定与五随机种子同模型 2×2 因子消融（图 1D–E；附表 S43–S45）及配对二分/三分对照（图 1B–C；附表 S1）在零跨模型混杂下剥离了 OpenKit "
                "的三项独立机制。第一，显式隔离 S_insuff 直接切断单臂新发状态的不可辨识误差，使全部架构误归因率一致下降并令 OpenKit 腰斩（14.3% → 7.0%）。"
                "第二，在真实多谱系缺失下（BMMC Fold A），供者和谐化多簇 OOD 亚群是降误主导因素——在同一套五头模型内部将 FAR@10% 由闭集无 OOD（30.1%）与单箱 "
                "Unknown（44.2%，两折均值 24.6%）大幅压降至单线程锁定 0.5%（两折均值 0.31%；多线程 BLAS Fold A 一致呈 43.2%–43.7% → 1.2%–1.5%），彻底证伪单箱 Unknown 启发式。"
                "第三，在跨测序平台（10x 3' → Seq-Well，五种子配对结果见图 1E 与附表 S44）场景中，查询锚点重中心化有效缓解跨平台距离门控饱和（同模型内将距离门控降低 13 倍："
                "23.1% → 1.8%，区别于相较内部原型 OpenKit-Proto 的 44 倍总降幅）、将全体查询细胞联合 OOD 标记比例由 27.3% 降至 12.2% 并改善单箱路由（7.5% → 4.9%，AURC 0.439 → 0.382）；"
                "但在 Seq-Well 多簇分支下，开启锚点在 5/5 种子一致令 FAR@10% 由 1.27 ± 0.28% 升至 2.87 ± 0.61%（同时在 GSE155673 上锚点开对多簇表现小幅占优或持平），"
                "表明锚点可有效控制距离门控过度触发，但最终基因归因收益取决于队列结构与下游处理策略。"
            ),
            (
                "与深度变分迁移、scAdam、无参考邻域及完备参考场景的客观边界定位",
                "16 方法总榜、同标尺完备参考对照（图 2E）与盲态 96 供者 192-ADT 外部验证（附图 S5）共同明确了各方法范式的客观适用区间。当同平台参考图谱已完整覆盖全部查询状态时"
                "（BMMC Complete_Ref，图 2E），OpenKit（均值 7.5%，AURC 0.361）与 Harmony、scPoli 表现持平，而 SingleR（4.4%，0.351）与 GPU scANVI OpenOOD（5.4%，"
                "0.351）呈现略低的描述性误差；类似地，在同平台 10x 3' GSE155673（作者真值与纯 39-ADT 缺失，图 4B）中，加载 OpenKit 自身 OOD 亚群与定理 2 后端的 GPU scANVI "
                "OpenOOD 取得更低点估计（8.3% vs 15.0%；13.0% vs 16.6%），却在跨平台 MARS-seq 骨髓瘤发生检出力崩塌（仅 1 次 FDR ≤ 0.05 调用 vs OpenKit 613 次）且依赖 GPU 训练。"
                "在盲态 96 供者 192-ADT Stephenson 队列（Hao 8 态已覆盖 92.7% 细胞且无单臂状态）上，OpenKit 仅用 32.6 秒纯 CPU 运行（对比 RTX 5090 GPU scANVI 142.4 秒与 "
                "scAdam 52.3 秒）并拦截了闭集血小板 TPM4 假阳性泄漏，但在纯抗体 CanonicalGate（+1.33 pp [−4.55, +7.21] 对 scANVI OpenOOD；FDR ≤ 0.05 经验 FAR 48.36% 对 OpenKit 闭集 46.52%）"
                "与 CrossSite（+1.00 pp [−4.36, +6.36]；51.45% 对 52.29%）两套标签下均既未确立优势也未确立 ±2.0 pp 实用等效，且多簇分支在强制前 10% 覆盖上的误归因高于同模型单箱"
                "（40.00% vs 34.33% CanonicalGate；43.00% vs 38.67% CrossSite；附图 S5B–C）。相反，当队列存在真实双臂供者支持不对称时——在 BMMC CaseOnly_EmergentState（端到端 RNA 与 134-ADT）、"
                "Tier A 天然零删除血液状态（N_Unident = 0，不可辨识误判率记为 N/E）及 Tier B 受控纯抗体血液谱系上，同时对照经典 2W_Forced 与两类可弃权两分解基线（2W_DropReNorm、2W_Shared2IUT）"
                "并经独立非循环分层 OLS 真值复核（附图 S6；附表 S51–S55）——唯有完整的 OpenKit 三分解能同时保住全组织精确守恒、消除主要单臂区室的不可辨识误判（避免 2W_DropReNorm 的 190/716 假阳性"
                "与 2W_Shared2IUT 的 14.3% 串漏）并提升纯状态内排序（WTop20 与 Indep_WTop20），同时须坦诚面对极端单臂区室上的 FDR≤0.05 召回收缩代价以及纯 RNA 迁移对照组串漏对 S_insuff 触发的制约。"
                "无参考 kNN 邻域 DE [16, 17] 凭借合成 BMMC 缺失表现令九情景平均 FAR@20% 与 AURC 略占优，却在真实多批次临床血液退化（RA 36d 第 15/16 名）且无法提供具名精确三分解恒等式。"
                "因此 OpenKit 的适用边界清晰明确：当图谱存在谱系缺失、跨平台偏移或双臂供者支持不对称时，以纯 CPU 高速计算、最低参考最坏遗憾（14.1 pp）、显式 S_insuff 弃权与精确协变量"
                "守恒提供稳健归因；而在参考覆盖 > 92% 且无 S_insuff 状态的队列上，更简洁的单桶或闭集迁移在强制前 10% 覆盖下具有同等乃至更高的点估计表现。"
            ),
            (
                "方法学透明性、重抽样方差与临床适用边界",
                "我们强调四项明确适用边界。第一，删组刀切法——在三个回顾外部队列中完全对称重跑（每块从零重跑 CellTypist、Harmony 与 OpenKit），在 E-MTAB-10026 中 OpenKit 与 Harmony "
                "每块重跑而 GPU scANVI/scPoli/scAdam 复用全队列预测仅每块重算定理 2——表明聚类方差与高参考覆盖使相对强基线的单队列 95% CI 跨越 0 及 ±2 pp 等效带（图 4A；表 3），"
                "因此严谨评测应立足多队列一致性、同模型控制消融、100% 对称冻结标签 S_insuff 验证（附图 S6）与具体生物学决策审计，而非单队列等效宣称。第二，供者样本量决定统计效能："
                "n = 11–16 小队列（Wilk、GSE155673、GSE230809、GSE153066）适合探索性筛选，而 n = 36–96 队列支持高置信 FDR ≤ 0.05 发现（如 Liu 46d 误归因率减半，E-MTAB-10026 较全队列 PB "
                "在 CrossSite 下由 68.9% 降至 51.5%、在 CanonicalGate 下由 57.0% 降至 48.4%）。"
                "第三，在稀疏信号对照（GSE164378，85 TP / 3,000 基因，强制前 10% 数学下界 71.7%）下应依据校准 FDR（0 调用，FAR N/A）而非固定比例截断决策。第四，尽管目前已有四个独立"
                "队列提供正交零 RNA 表面蛋白真值（BMMC 134-ADT、GSE155673 39-ADT、GSE164378 54-ADT 及盲态 E-MTAB-10026 192-ADT），在线性全转录组 CP10K 尺度上进行回归是实现精确加和组成守恒的数学前提（非线性对数或负二项连接函数会破坏跨状态按比例精确加和）；后续结合离群供者稳健回归（如 Huber 或缩尾估计）、非线性广义线性混合模型与空间蛋白组学，仍是重要的拓展方向。"
            ),
        ],
    ),
    (
        "结论（Conclusions）",
        [
            (
                None,
                "OpenKit（openkit-sc）为多供者单细胞差异表达提供了形式化的开放集可识别性边界——在隔离单臂缺支持状态贡献（S_insuff）的同时，将细胞组成偏移与协变量校正后的状态内转录调控精准分离。"
                "通过整合显式 S_insuff 弃权、组盲供者和谐化多簇 OOD 亚群细分、数据集内列标准化球面 OOD 门控与锚点重中心化、协变量校正精确三分解守恒恒等式（定理 1–2）"
                "以及 Smyth EB 1× IUT 主导检验——并坦诚报告锚点权衡、强基线对比、重抽样方差与临床适用边界——OpenKit 为不完美参考图谱和跨平台单细胞队列归因提供了透明、可复现的方法学框架。"
            ),
        ],
    ),
    (
        "研究方法（Methods）",
        [
            (
                "队列整理、供者外折划分与全转录组文库 CP10K 归一化",
                "全部 10 个人类单细胞系统（1,279,832 质控细胞、340 供者；表 1；明确区分 Public_Raw_Input 与 Processed_Analysis_Object 的 40 行输入 SHA256 清单见附表 S45）"
                "均从公开库获取并保留原始整数 UMI 矩阵：（1）Hao PBMC 3' 参考（161,764 细胞、8 供者；Day 0 健康参考在 8 个主要白细胞状态内每态下采样 ≤ 2,500 细胞，计 18,259 细胞）[23]；"
                "（2）Luecken BMMC 134-ADT（GSE194122；90,261 细胞、9 供者、4 中心、7 主要谱系；严格零泄露跨中心外折：Fold A 以 site1–2 训练并测试 site3–4 未见供者 D6–D9，Fold B 以 "
                "site3–4 训练并测试 site1–2 未见供者 D2–D5，剔除跨中心重复供者 donor1；共 30 组合 = 2 折 × 3 参考情景 × 5 差异场景）[54]；（3）COVID-19 39-ADT（GSE155673；"
                "56,482 细胞、12 供者）[36]；（4）Wilk Seq-Well（GSE150728；44,721 细胞、13 供者）[35]；（5）MARS-seq 骨髓瘤（GSE117156；54,753 细胞、66 供者；预锁定回顾外部）[37]；"
                "（6）Liu 10x 5' COVID-19（GSE161918；125,117 细胞、46 供者，~COVID+Age+Sex；预锁定回顾外部）[46]；（7）多批次 RA 自免外周血（Binvignat 等 [55]，CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b；108,717 个 10x 3' v3 细胞、36 供者 [18 RA vs 18 匹配健康对照]，~RA+Sex+Stage+Batch；预锁定回顾外部）；（8）与第 1 项共享同一批 8 名志愿者 P1–P8 的 10x 5' 54-ADT 配对疫苗队列（GSE164378；49,147 细胞、8 供者 × Day 0/2，~Day2+Donor；跨化学稀疏对照，在 340 去重供者总数中已扣除重叠）[23]；"
                "（9）Stephenson 10x 5' 192-ADT COVID-19 PBMC（E-MTAB-10026；纳入双臂均衡中心 Cambridge [36v11] 与 Newcastle [39v10] 的 96 名独立 ADT+ 基线供者，剔除单臂 Sanger 并实施"
                "每供者组盲上限 ≤ 2,500 细胞得 214,362 个细胞，~COVID+Site+Sex+Age_z；时间戳锁定盲态外部验证，协议 SHA256 = ffca4b46...；候选队列 GSE228597 [70] 因 100% 病例–批次共线性"
                "已于建模前剔除）[48]；及（10）9 队列人类 IVDD 髓核图谱（374,508 细胞、54 供者：7 手术发现队列 253,686 细胞、尸体 GSE230809 59,943 细胞、手术 GSE153066 60,879 细胞）[38, 47, 56–60]。"
                "全转录组 CP10K 在筛选前 3,000 共享表达基因前基于全基因组总 UMI 计算：L_i = Σ_{all g'} C_{i,g'}，X_{i,g}^CP10K = 10⁴ · C_{i,g} / max(L_i, 1)，"
                "X_{i,g}^log = ln(1 + X_{i,g}^CP10K)。"
            ),
            (
                "正交零 RNA 表面蛋白（ADT）参考真值定义",
                "为在四项独立基准中杜绝 RNA 标志基因循环性，细胞真值完全基于表面蛋白抗体计数（ADT）零 RNA 参与构建：（1）BMMC GSE194122（134-ADT）在每一跨中心训练外折内"
                "独立对 CLR 蛋白特征标准化（截断 [−8, 8]）并拟合 L2 逻辑分类器（C = 0.5；参考端用供者内留一交叉预测，测试端由训练外折外推），16 种评测方法仅见 GEX RNA；"
                "（2）GSE155673 纯 39-ADT 仅依 CLR 表面蛋白划分 8 白细胞门控（同步评测缺乏 CD41/CD235a 的 Natural8Ref 与省略单核/B/浆母细胞的 OmitMonoBPB，并经 "
                "MarkerExcluded 剔除 158 个经典谱系、线粒体、核糖体、HLA 与免疫球蛋白基因）；（3）GSE164378 纯 54-ADT 纵向 Day 0 vs Day 2 细胞状态完全依据 54 抗体面板门控；"
                "（4）盲态 E-MTAB-10026 纯 192-ADT 对 188 种非同型对照 TotalSeq-C 抗体执行细胞级 CLR 归一化并扣除供者匹配同型背景，并列构建两套 12 态定义以透明化解协议第 3 节与第 5 节分歧"
                "（两套细胞一致率 68.55%）：Pure192ADT_CanonicalGate_12State（100% 纯抗体确定性门控规则、零作者标签、零 RNA，协议§5；并在 Tier A S_insuff 验证中增设天然 AB_CD14 > 0.45 且 "
                "AB_SIGLEC1 > 1.0 的 CD14_Mono_CD169hi 亚态）以及 Pure192ADT_CrossSite_12State（仅输入 192-ADT 蛋白但以作者聚类为训练标签的跨中心 L2 逻辑分类器，协议§3；补充说明 S5、S7；附表 S46–S54）。"
            ),
            (
                "五头供者外校准集成与锚点重中心化球面 OOD 门控（transfer.py）",
                "与冻结核心代码 openkit_sc/transfer.py:87–364 完全一致（表 5）：OpenKitTransferModel 按参考 X^log 方差选取 H = 1,200 共享高变基因并拟合五种组盲迁移头"
                "（零疾病标签）。其中 _zscore_cols(X) 在各自数据集内部按基因列跨细胞执行 z-score 标准化（axis = 0，减列均值除以列标准差 + 10⁻⁶，截断至 [−8, 8]），"
                "_row_l2_normalize(X) 按单细胞行执行 L2 单位球面归一（axis = 1）：G1（cosine_uncentered）未中心化行 L2 归一高变基因类质心；G2（cosine_zscored）数据集内"
                "按基因列 z-score 标准化后再行 L2 归一的高变基因类质心；G3（logreg_selfz_sph）在数据集内按基因列 z-score 表达的 TruncatedSVD（n_pcs = min(40, H−1, N−1)）"
                "投影上再按数据集内 PC 列标准化（axis = 0）并行 L2 归一（axis = 1）后的 L2 逻辑回归（C = 2.0, max_iter = 300）；G4（mlp_selfz_sph）同一球面 PCA 特征上的"
                "双层 MLP（(64, 32), alpha = 10⁻², max_iter = 80, 早停）；以及 G5（logreg_ref_pca）采用参考基因与 PC 均值/标准差标准化的 PCA L2 逻辑回归（C = 0.5；G3–G5 均衡"
                "抽样上限 15,000 参考细胞）。将参考供者分为 min(n_ref_donors, 4) 折以最小化供者外负对数似然拟合各头温度 T_g（log T_g ∈ [−2, 5]），并收集供者外球面余弦距离 "
                "d_cos(i) = 0.5(1 − max_k cos(z_self_unit(i), C_pca_unit[k])) + 0.5(1 − max_k cos(x_self_unit(i), C_2[k]))，计算汇总参考中位数 m_ref、MAD_ref = max(1.4826·MAD, "
                "10⁻³)、汇总 98 百分位 q_ref = quantile(oof_d_cos, 0.98) 及尾部倍率 z_ref = max((q_ref − m_ref)/MAD_ref, 2.0)。查询预测时，G1–G4 平均得 p_inv，由组盲一致度 "
                "a = mean(argmax p_inv == argmax p_ref) 定权 w_ref = clip((a − 0.55)/0.30, 0, 1) × 0.20 得 p_ens = (1 − w_ref) p_inv + w_ref p_ref。当开启 enable_anchor_recenter "
                "且高置信锚点集 A = {i : max_k p_ens(i,k) ≥ 0.70} 满足 |A| ≥ 200 时，令 τ_query = max(q_ref, m_anc + z_ref · MAD_anc)（否则 τ_query = q_ref）。满足 d_cos(i) > "
                "τ_query 或 max_k p_ens(i,k) < 0.55 的查询细胞计入全体查询联合 OOD 集合（补充说明 S2）。"
            ),
            (
                "组盲供者和谐化 OOD 亚群细分（pipeline.py）",
                "与冻结核心代码 openkit_sc/pipeline.py 完全一致（表 5）：OpenKit 零细胞删除且全程屏蔽疾病标签。当 N_ood ≥ 100（min_ood_cells = 100）时，在 OOD 细胞内"
                "选取前 min(800, G) 高离散基因并标准化，执行 TruncatedSVD（n_pc = min(15, N_ood − 1, n_hvg − 1)，最高 15 维），若 OOD 内含 ≥ 2 名供者则执行仅针对供者 ID 的 "
                "Harmony 校正（max_iter_harmony = 8）[22]，随后由固定种子 MiniBatchKMeans（n_init = 5, batch_size = 2,048）划分为 nc = min(4, max(1, N_ood // 200)) 个"
                "亚群（min_cells_per_cluster = 200），形成 K_open = K_ref + nc 个互斥状态。若 N_ood < 100，则不新增 OOD 簇（K_open = K_ref）。"
            ),
            (
                "定理 1 与定理 2：供者级精确三分解恒等式与协变量校正守恒（inference.py）",
                "与冻结核心代码 openkit_sc/inference.py 完全一致（表 5）：设 d ∈ {1, ..., D} 索引供者，条件 c_d ∈ {0, 1}，状态比例 π_{d,k}，全转录组 CP10K 伪体表达 "
                "e_d(g) = Σ_k π_{d,k} μ_{d,k}(g)。状态 k 进入 S_shared 当且仅当双臂总细胞权重均 ≥ 10.0 且每臂至少 min(2, n_arm_donors) 名供者各贡献 ≥ 2.0 细胞；其余进入 "
                "S_insuff。定义组盲汇总锚点 q_pool[k] = mean_d(π_{d,k})、μ_pool[k,g] = mean_d(π_{d,k} μ_{d,k}(g)) / max(q_pool[k], 10⁻¹²)、基线 E_0(g) = Σ_{k ∈ S_shared} "
                "q_pool[k] μ_pool[k,g] 以及汇总缩放分母 s_pool(g) = mean_d(e_d(g)) + 0.1（EPS_CP10K = 0.1），定理 1 构造 Y_d^tot(g) = (e_d(g) − E_0(g)) / s_pool(g)、"
                "Y_d^shift(g) = [Σ_{k ∈ S_shared} (π_{d,k} − q_pool[k]) μ_pool[k,g]] / s_pool(g)、Y_d^within(g) = [Σ_{k ∈ S_shared} π_{d,k} (μ_{d,k}(g) − μ_pool[k,g])] / s_pool(g) "
                "与 Y_d^insuff(g) = [Σ_{k ∈ S_insuff} π_{d,k} μ_{d,k}(g)] / s_pool(g)，满足逐点恒等式 Y_d^tot(g) ≡ Y_d^shift(g) + Y_d^within(g) + Y_d^insuff(g)。"
                "定理 2：对任意满秩供者设计矩阵 X ∈ ℝ^{D × p}（含截距、条件列及年龄/性别/批次/配对供者协变量 Z），施加共用伪逆 OLS 投影 P_X = (X^T X)^+ X^T 即保证精确线性守恒 "
                "β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff)（实测 IEEE-754 最大误差 ≤ 1.24 × 10⁻¹⁴；附图 S1B）。"
                "需要说明，在线性全转录组 CP10K 尺度（按基因以 s_pool 缩放）而非非线性对数或负二项连接函数上分解，是保证精确加和组成守恒的数学前提，因为非线性变换会破坏供者恒等式 e_d(g) = Σ_k π_{d,k} μ_{d,k}(g)；有限样本供者方差则通过下述 Smyth 经验贝叶斯收缩跨基因稳健化。"
            ),
            (
                "经验贝叶斯调节 t、Berger 1× IUT 主导性检验与独立评测真值裕度",
                "与 inference.py:482–523 完全一致：在活跃基因（mean_d e_d(g) > 0.05）上对各分量残差方差 s_m²(g)（df = D − p）执行 Smyth 经验贝叶斯收缩 [52] 得 df_tot = d_0 + df。"
                "为检验严格 1× 幅度主导 |β_within(g)| > max(|β_shift(g)|, |β_unident(g)|)，OpenKit 在精确配对供者线性对比 Y_d^within − Y_d^shift 与 Y_d^within + "
                "Y_d^shift（若 S_insuff 非空则并含 Y_d^within ± Y_d^unident）上实施 Smyth EB 调节 t 检验，计算正负半空间交并 p 值 p_w,pos(g) = max(p_{W−S>0}, p_{W+S>0}, ...) 与 "
                "p_w,neg(g) = max(p_{−(W+S)>0}, p_{−(W−S)>0}, ...)，直接给出 p_dom,within(g) = clip(2 · min(p_w,pos(g), p_w,neg(g)), 0, 1)（β_shift 对称处理）并送入活跃基因的 "
                "Benjamini–Hochberg FDR 校正 [62]（由于 W − S > 0 ∧ W + S > 0 在数学上已蕴含 W > |S| ≥ 0，冻结代码 inference.py:518 不再额外施加外层 max 步）。"
                "严格区别于统计推断内的 1× IUT，基准评测真值标注器（inference.py:730–745）采用独立 1.5× / 1.25× 裕度（mag_thresh = 0.15）：Composition / Within 需 ≥ 0.15 且 "
                "> 1.5× 其余项，Unidentifiable 需 ≥ 0.15 且 > 1.25× 其余项，Null 三者均 < 0.075，余为 Mixed。"
            ),
            (
                "对称重抽样、单线程复现核验范围、并列安全风险–覆盖与详尽十系统输入哈希清单",
                "全部 16 种总榜方法——及在盲态 E-MTAB-10026 上新增评测的 scAdam（scParadise 1.2.0 [69]，兼评原生单箱未知与 OpenKit 多簇 OpenOOD 两版）——共享完全一致的全转录组 "
                "CP10K 输入、3,000 表达基因、供者设计矩阵与（全部参考锚定方法）定理 2 EB-IUT 后端；GPU scPoli [29, 31]、scANVI [30] 与 scAdam [69] 运行于单张 NVIDIA RTX 5090"
                "（32 GB 显存），配合全队列伪体 EB DE [5, 52] 与无参考 kNN 邻域 DE [17] 构成评测套件。由于多线程 BLAS 浮点归约可轻微扰动 max p_ens = 0.55 边界附近约 0.01% 的细胞，"
                "同模型 2×2 消融（附表 S43–S44）、盲态 E-MTAB-10026 验证（附表 S46–S50）与随包 /tmp 核验脚本均锁定单线程 BLAS（OMP/OPENBLAS/MKL/NUMEXPR = 1）。"
                "数组级逐比特重复一致（d_cos 与 p_ens max|diff| = 0.0）已直接核验于随包真实人类骨髓 Fold A 样本，而指标级逐比特重复一致（FAR_cov10 max|diff| = 0.0）已直接核验于"
                "锁定 Wilk seed=42 复跑测试（历史 16 方法全套基准未在单线程下全部重跑）。完整软件依赖版本与全部 10 个人类系统 40 行输入文件的 SHA256 哈希清单（明确标注 "
                "Public_Raw_Input 与 Processed_Analysis_Object）归档于附表 S45。并列安全风险–覆盖评测（inference.py:805–878）按置信度稳定 mergesort 降序排列，对精确并列块赋块均值误差，"
                "并在 5%–100% 覆盖的 40 等距网格上梯形积分 AURC；当 FDR ≤ 0.05/0.10 下 N_Called = 0（如 GSE164378）时，经验 FAR 显式报告为 N/A。配对不确定度采用留一供者（n = 12–13）"
                "或分层删组刀切法（22×3d MARS-seq、23×2d Liu、18×2d RA 及 E-MTAB-10026 21 个中心×状态块）[61]：三项回顾外部队列中 OpenKit、Harmony 与 CellTypist（majority_voting=True）"
                "均在每个块内从零重跑；E-MTAB-10026 10 方法基准中 OpenKit、1-Bin、Closed 与 Harmony 每块重跑迁移与聚类，而 GPU scANVI、scPoli 与 scAdam 复用全队列细胞预测仅每块重算定理 2"
                "（明确标注为非对称 GPU 重抽样）；独立 S_insuff 验证（附表 S51–S55）将三分解与 2W_Forced、可弃权 2W_DropReNorm 及可弃权 2W_Shared2IUT 置于 100% 冻结对称的细胞标签与相同 t_dom 评分后端下，"
                "并严格将零阳性分母标注为 N/E 而非 0.00。冻结版 openkit-sc v2.0.0（SHA256 = "
                "d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29）、56 张附表、锁定协议（V24/V25/V26）、E-MTAB-10026（96 供者）/Wilk（13 供者）/BMMC CaseOnly 充分统计量 "
                "fixture、零绝对路径独立核验脚本 reproduce_sinsuff_external_validation.py 及 8 项单线程 /tmp 复现脚本均随包交付于 reproducibility_final/。"
            ),
        ],
    ),
    (
        "声明（Declarations）",
        [
            (
                "伦理审批与参与同意（Ethics approval and consent to participate）",
                "不适用。本研究仅对公开发表并已去标识化的人类单细胞转录组数据集进行二次分析，所有原始研究均已获各自机构伦理委员会批准及参与者知情同意。"
            ),
            (
                "发表同意（Consent for publication）",
                "不适用。本稿件不包含任何可识别个人身份的临床数据或影像。"
            ),
            (
                "数据与代码可用性（Availability of data and materials）",
                "全部 9 项人类公开研究（10 套测序队列）均可通过 GEO、ArrayExpress/BioStudies 与 CZ CELLxGENE 获取（GSE164378 [P1–P8 志愿者 10x 3' 与 10x 5']、GSE194122、GSE155673、GSE150728、GSE117156、GSE161918、CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b [Binvignat 等 RA 外周血]、E-MTAB-10026，以及全部 9 套人类 IVDD 队列 GSE165722、GSE251686、GSE199866、GSE205535、GSE255768、GSE160756、GSE244889、GSE230809、GSE153066；原始/处理输入哈希见附表 S45；全部 56 张附表及已知注入标签半合成误归因压力测试附表 S56 见 Additional file 2，补充说明与附图见 Additional file 1）。冻结版 openkit-sc v2.0.0 源码（MIT 许可）、"
                "CLI 工具、全部 56 张附表（Supplementary_Tables_S1_to_S56.xlsx）、真实 BMMC Fold A 样本、E-MTAB-10026/Wilk/BMMC 充分统计量 fixture、锁定协议及 8 项隔离 /tmp 复现入口"
                "（bash reproduce_final_independent_verify.sh；独立重算命令 python scripts/reproduce_sinsuff_external_validation.py --bundle-dir .）随包交付于 reproducibility_final/"
                "（目标公开代码仓库：https://github.com/babarose2023/openkit-sc；归档 Zenodo DOI 将于正式发表前通过 GitHub Release 生成）。"
            ),
            (
                "利益冲突（Competing interests）",
                "作者声明不存在任何潜在利益冲突。"
            ),
            (
                "基金资助（Funding）",
                "本研究未获得外部基金资助。"
            ),
            (
                "作者贡献（Authors' contributions）",
                "张江（JZ）负责研究构思、OpenKit 统计方法学设计、openkit-sc 软件开发、基准评测与独立验证分析、图表可视化及论文初稿撰写；"
                "董子涵（ZD）协助数据整理、验证复核、统计分析及稿件审校修订；李明（ML）参与临床队列解读、方法学核验及稿件审校修订。全体作者均已审阅并同意最终稿件。"
            ),
            (
                "致谢（Acknowledgements）",
                "衷心感谢复旦大学附属华山医院骨科与深圳大学医学部在研究平台与计算资源方面给予的支持，并感谢公开发布上述十套人类单细胞与 CITE-seq 参考及临床数据集的各研究团队与联盟。"
            ),
        ],
    ),
]

# Compact, non-redundant Chinese Figure Legends ensuring EVERY Figure + Caption <= 225 mm!
FIGURE_LEGENDS_ZH = [
    (
        "图 1. OpenKit 核心架构、S_insuff 概念机理、实证三分解增益与锁定同模型 2×2 消融。",
        "（A）纯矢量绘制的四阶段 openkit-sc v2.0.0 流程（精确阈值见表 5）：（1）健康参考图谱（K_ref，1,200 HVGs）与多供者临床队列（含椎间盘与外周血全转录组 CP10K 及协变量矩阵 X = [1, cond, Z]）；（2）五头球面 OOD 门控（G1–G5，汇总 q_98 锚点重中心化，d_cos > τ_query 或 max p_ens < 0.55）；（3）组盲供者 Harmony OOD 多簇细分（N_ood ≥ 100、≤ 15 PCs、k_ood ≤ 4，零细胞丢弃）与病例–对照双臂供者支持划分（S_shared ≥ 2 供者且 ≥ 10 细胞/组 vs 单臂 S_insuff）；以及（4）精确守恒三分解（≤ 1.24 × 10⁻¹⁴）与 Smyth EB 1× IUT，将 β̂_unident（S_insuff）作为第三项独立保留并对具体基因归因弃权。"
        "（B）病例独现新发状态（S3*，+2.0）概念示意：强行二分法导致不可辨识信号泄漏（示例分摊 +1.0 / +1.0），而 OpenKit 将其隔离于 β̂_unident 干净弃权。"
        "（C）BMMC CaseOnly_EmergentState 上配对二分法（红）与三分解（深蓝）20% 覆盖不可辨识误归因率实证对比（附表 S1）。"
        "（D）单线程锁定 BMMC 16 缺失同模型消融（四项 2×2 因子组合加一项无 OOD 闭集参照；附表 S43）。"
        "（E）五随机种子 Wilk Seq-Well 锚点重中心化配对轨迹（附表 S44）：上，距离门控 OOD（23.1% → 1.8%）与全体查询联合 OOD（27.3% → 12.2%）；下，单箱 FAR@10%（7.5% → 4.9%，↓）对比多簇 FAR@10%（1.3% → 2.9%，5/5 种子 ↑）。"
    ),
    (
        "图 2. 人类骨髓（BMMC GSE194122）按外折分层受控缺失、实时开放集路由与同标尺完备参考对照。",
        "（A）未见供者 Fold A（D6–D9；n = 4,515）同时省略 Myeloid* 与 B* 时的 UMAP（134-ADT CLR 真值；空心圆标示 OpenKit 实时 OOD）。"
        "（B）Fold A 行归一化混淆矩阵（%）及精确细胞数（n = 236–1,576），省略的 B* 与 Myeloid* 清晰路由至独立 OOD 亚群，已建模红系、HSPC 与 NK 保持 85%–93% 对角纯度。"
        "（C）10 方法在 BMMC 16 缺失情景按外折分层的 FAR@10% 点线对比（实心圆 Fold A，空心菱形 Fold B；† 标示同批 RTX 5090 GPU 对照；附表 S4–S5）。"
        "（D）16 缺失情景按外折分层的 10%–50% 风险–覆盖曲线（实线 Fold A，虚线 Fold B）。"
        "（E）与图 C 共用完全相同 FAR@10% 标尺与 10 方法排序的完备参考描述性对照（10 组合、零缺失，未预设非劣效边界）。"
    ),
    (
        "图 3. 2×2 共用坐标 UMAP 门控对比、五组跨平台距离与联合 OOD 审计、谱系特异性及分栏配对刀切法森林图。",
        "（A）Wilk Seq-Well PBMC 由 10x 3' 迁移的 2×2 共用坐标 UMAP（列：OpenKit-Proto vs OpenKit；行：距离门控 vs 联合 OOD；分层 18,344 细胞展示保留 100% 稀有未建模细胞，标题标示全部 44,721 细胞精确比例；OpenKit 联合 OOD 格严格区分距离门控已建模细胞 [深蓝，n = 149]、仅置信度门控已建模细胞 [天蓝，n = 1,191] 与未建模谱系 [橙]）。"
        "（B）全部五组跨平台迁移双指标审计，并列展示距离门控（实心）与全体查询联合 OOD（空心；附表 S6）。"
        "（C）Wilk 各谱系 OpenKit OOD 富集，四个未建模谱系严格占据前四位（附表 S7）。"
        "（D）Wilk（n = 13）与 GSE155673（n = 12）按 10%（左，深蓝）与 20%（右，橙）分栏排布的留一供者 ΔFAR 森林图，开口箭头（←/→）标示截断范围并内联精确区间（完整见表 3）。"
    ),
    (
        "图 4. 回顾性对称与盲态外部刀切法森林图、正交零 RNA 39-ADT 基准与 Liu 46d 误报–效能归因分析。",
        "（A）全幅跨三大预锁定回顾外部队列（MARS-seq 66d、Liu 46d、RA 36d，每块完全对称重跑）、纯 39-ADT 缺失及盲态 96 供者 192-ADT 外部队列（E-MTAB-10026，21 中心×状态块；并列呈现纯抗体 CanonicalGate 与 CrossSite；†标示 GPU scANVI/scAdam 复用全队列预测仅每块重算定理 2；附表 S37–S39、S47）的配对 ΔAURC 95% CI 森林图：相对强基线的单队列 95% CI 跨越 0 及 ±2 pp 实用等效带（完整 192-ADT 与独立 S_insuff 审计见附图 S5–S6）。"
        "（B）正交 GSE155673 纯 39-ADT 零 RNA MarkerExcluded 基准，并列展示多谱系缺失（彩色柱）与缺乏 CD41/CD235a 的粗粒度 8 门控蛋白真值（灰柱）。"
        "（C）Liu 46d（~COVID + age + sex）FDR ≤ 0.05 误报–召回权衡前沿。"
        "（D）Liu 46d 参考归因象限图：确认 785 个状态内 DE 基因（深蓝），拦截 226/328 全队列伪体假阳性（橙）并挽救 8/8 纯组成偏移基因（红菱形）。"
    ),
    (
        "图 5. 人类椎间盘退变（IVDD）九队列图谱（374,508 细胞、54 供者）临床压力测试与边界审计。",
        "（A）七队列手术发现髓核图谱 UMAP（253,686 质控细胞，8 细胞状态）。"
        "（B）两段式原始 UMI 内皮审计（附表 S35）：上，各队列质控细胞原始 PECAM1⁺ 精确检出率与 n/N 分母，凸显尸体队列 GSE230809 稀疏检出（0.03%）对比手术发现（4.23%）及手术 GSE153066（5.23%）；下，GSE230809 中严重背离原始检出的未中心化闭集内皮指派（84.4%–89.5%）经 OpenKit 重中心化闭集（8.2%）及完整开放集压降至 1.15%（GSE153066 为 0.43%）。"
        "（C）GSE230809 预锁定 SHA256 外部复现终点（Track B 可靠性边界；附表 S31）。"
        "（D）精确供者年龄分布（左；附表 S36）与 GSE230809 ~Deg + Age 定理 2 状态转移（右：804 → 449 名义 p_dom < 0.05 基因；0 FDR ≤ 0.05）。"
        "（E）GSE153066 前六位编码蛋白 HGNC 探索性候选基因 ~Deg + Age + Sex 定理 2 精确分解（均名义 p_dom < 0.05；0 FDR ≤ 0.05）。"
    ),
    (
        "图 6. 稀疏信号纵向配对对照、九情景帕累托前沿、CPU 耗时拆分与统一诊断部署工作流。",
        "（A）纵向配对疫苗对照（GSE164378 5' 54-ADT，8 供者配对，N_TruePos = 85/3,000）：独立顶部状态栏将 FDR ≤ 0.10 零调用方法（0 调用、经验 FAR 不可计算 N/A；配对守恒 1.85 × 10⁻¹⁵）清晰区隔于下方 0% FAR 基线；青色虚线标示强制调用前 10% 的精确数学下界 71.7%，而全队列伪体 PB 触发 44 次 FDR ≤ 0.10 调用且 FAR 高达 63.6%（附表 S24）。"
        "（B）15 方法九情景平均 FAR@10% 与平均 AURC 帕累托前沿（全队列 PB 超界于 39.3% / 0.563；完整 16×10 矩阵见附图 S1A、S2）。"
        "（C）后拟合查询归因线性 O(N) 纯 CPU 扩展性（5k 至 80k 细胞 4.69 秒，0.59 秒/万细胞），插框标示一次性参考拟合耗时（表 4；附表 S41–S42）。"
        "（D）纯矢量临床部署决策工作流（openkit_decompose_anndata）：参考覆盖充分时（2A）直接核查双臂供者支持、避免冗余 OOD 过分割；参考存在谱系缺失或跨平台偏移时（2B）先行球面 OOD 门控与多簇亚群发现；两条路径共同汇聚进入统一协变量校正三分解引擎（≤ 1.24 × 10⁻¹⁴）并输出三类可操作临床归因结果。"
    ),
]
