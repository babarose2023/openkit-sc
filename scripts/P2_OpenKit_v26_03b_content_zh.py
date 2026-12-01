#!/usr/bin/env python3
"""
P2_OpenKit_v26_03b_content_zh.py
Complete, fluent academic Chinese full-text translation mirrored 1:1 to the
cleaned *Genome Biology* Method English manuscript (Table 1->5, Fig 1->6, Refs 1->70).
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

_V17 = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/results/v17_sprint_audit")


def _v25_sinsuff_paragraphs_zh() -> list[tuple[str | None, str]]:
    """Dynamically builds TSV-verified Chinese S_insuff 4-method validation paragraphs."""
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
        ["Unident_FC_Cov20", "FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20", "Indep_WTop20"]
    ].mean()

    def pct(sc, m, col):
        return f"{float(dma.loc[(sc, m), col]) * 100:.1f}%"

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

    p1 = (
        "鉴于 12 态 E-MTAB-10026 面板中存在 0 个单臂支持不足状态（S_insuff），我们专门实施了独立队列验证，将 OpenKit 三分解（S_insuff）"
        "与三类严格匹配的两分解基线并列比较——经典强制两分解（2W_Forced）、删除 S_insuff 细胞后重归一化共享比例的可弃权两分解（2W_DropReNorm），"
        "以及屏蔽 S_insuff 但不在 Berger IUT 内引入 Y_d^unident 的可弃权双项 IUT 两分解（2W_Shared2IUT）——全程冻结细胞标签 W、协变量设计 X 及同一 "
        "Smyth EB-IUT 评分后端（研究方法；补充说明 S6；附图 S6；附表 S51–S55）。纯状态内召回率严格仅以真实状态内基因为分母计算"
        "（联合前 20% 中的 PureWithin_Rec20 与按 score_dom_within 排序的 PureWithin_WTop20，彻底区分于含组成项的 Power_cov20），"
        "并辅以不依赖 OpenKit 三分解公式的独立分层逐态供者 OLS 归因真值（Indep_WTop20）；零阳性情景（N_Unident = 0）严格标注为不可估计（N/E）而非 0.00。"
        "首先，在骨髓 BMMC CaseOnly_EmergentState（4 组跨外折缺失情景；附表 S55；附图 S6A–B）中，OpenKit 三分解在端到端 RNA 迁移下将 20% 覆盖不可辨识误归因"
        f"相对全部三类两分解基线均压低约一半（2W_Forced {bm_r.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}%、2W_DropReNorm "
        f"{bm_r.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}%、2W_Shared2IUT {bm_r.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}% → "
        f"OpenKit 三分解 {bm_r.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}%；FAR@10% {bm_r.loc['2W_Forced','FAR10']*100:.1f}% / "
        f"{bm_r.loc['2W_DropReNorm','FAR10']*100:.1f}% / {bm_r.loc['2W_Shared2IUT','FAR10']*100:.1f}% → {bm_r.loc['OpenKit_3Way','FAR10']*100:.1f}%；"
        f"PureWithin_WTop20 {bm_r.loc['OpenKit_3Way','PureWithin_WTop20']*100:.1f}%；Indep_WTop20 {bm_r.loc['OpenKit_3Way','Indep_WTop20']*100:.1f}% 对 "
        f"{bm_r.loc['2W_Shared2IUT','Indep_WTop20']*100:.1f}%–{bm_r.loc['2W_DropReNorm','Indep_WTop20']*100:.1f}%），在精确 134-ADT 标签下彻底降至 "
        f"{bm_a.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}%（对照 {bm_a.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}% / "
        f"{bm_a.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}% / {bm_a.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}%；Indep_WTop20 "
        f"{bm_a.loc['OpenKit_3Way','Indep_WTop20']*100:.1f}%）。其次，在天然零删除外周血情景中，全部三组天然情景的 N_Unident = 0，故不可辨识误归因率严格为 N/E；"
        "但在 E-MTAB-10026 纯抗体 CD14_Mono_CD169hi（2,107 COVID vs 8 健康细胞；需说明 CD169hi 属连续干扰素激活亚态而非离散发育谱系）上，三分解将总体 FAR@10% "
        f"由 {pct('EMTAB_Pure192ADT_CD169hi','2W_Forced','FAR10')}（2W_Forced 与 2W_DropReNorm）降至 "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','FAR10')}（21/21 块全胜，对称 95% CI "
        f"{jci('EMTAB_Pure192ADT_CD169hi','2W_Forced','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}）、将 PureWithin_WTop20 由 61.2%/62.7% 提至 67.0%（21/21 胜）、"
        f"将独立分层 OLS Indep_WTop20 由 35.6% 提至 38.3%（21/21 胜，N = 371）、并将名义 BH FDR≤0.05 召回较 2W_Forced 由 71.5% 提至 74.5%"
        f"（救回 ISG15、MX1、OAS1：{isg_2w}/{len(s_isg)} → {isg_3w}/{len(s_isg)}；2W_DropReNorm 为 76.0%；附表 S54），"
        f"相对 2W_Shared2IUT 差值近零（ΔPureWithin_WTop20 = {jci('EMTAB_Pure192ADT_CD169hi','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}，"
        f"ΔPureWithin_FDR05 = {jci('EMTAB_Pure192ADT_CD169hi','2W_Shared2IUT','Delta_WiFDR05_pp','CI95_WiFDR05_Lo','CI95_WiFDR05_Hi')}）。"
        f"未删减临床 51 亚群（FAR@10% 51.7% → 40.3%，PureWithin_WTop20 66.8%/65.7% → 74.2%，对 2W_Shared2IUT "
        f"{jci('EMTAB_Clinical_FullClustering','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}，"
        "名义 BH FDR≤0.05 召回由 53.7%/51.9% 收缩至 35.6% [2W_Shared2IUT 39.6%]）与 Wilk Activated Granulocyte（PureWithin_WTop20 维持 98.4%，"
        f"对 2W_Shared2IUT {jci('Wilk_Natural_ActivatedGranulocyte','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}）共同证实 N_Unident = 0 时二者高度接近。"
    )

    p2 = (
        "第三，在 E-MTAB-10026 全部四项受控纯抗体不对称支持谱系（0 健康与 1 健康供者边界；附图 S6A–D；附表 S51–S52）上，OpenKit 三分解在纯状态内排序上"
        "与 2W_Shared2IUT 持平，并以 100% 对称 21 块刀切法优于 2W_Forced 与可弃权 2W_DropReNorm：（1）Platelet_CD41（N_Unident = 0，不可辨识率 N/E；"
        f"FAR@10% 32.0%/31.3% → 28.7%；PureWithin_WTop20 62.9%/63.4% → 64.4%；Indep_WTop20 36.7% → 37.5%；名义 FDR≤0.05 召回 72.2%/74.6% → 74.4%）；"
        f"（2）Plasmablast（N_Unident = 5；PureWithin_WTop20 63.2% → 77.2%，{jci('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}，"
        f"对 2W_Shared2IUT {jci('Ctrl_Asym_Plasmablast_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}；Indep_WTop20 32.7% → 39.8%；"
        f"FAR@10% 32.7% → 17.3%，{jci('Ctrl_Asym_Plasmablast_0Hlt','2W_DropReNorm','Delta_FAR10_pp','CI95_FAR10_Lo','CI95_FAR10_Hi')}）；"
        f"（3）RBC_CD235ab（N_Unident = 2；PureWithin_WTop20 62.2% → 83.5%，{jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}，"
        f"对 2W_Shared2IUT {jci('Ctrl_Asym_RBC_CD235ab_0Hlt','2W_Shared2IUT','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}；FAR@10% 28.3% → 5.7%；"
        "2W_DropReNorm 在名义 FDR≤0.05 下误报 1/2 例不可辨识基因，OpenKit 为 0/2）；（4）CD14_Mono（N_Unident = 716；固定 192-ADT 标签下的同估计量内部一致边界，"
        "OpenKit 三分解相对 2W_Shared2IUT 的关键增量在于将 Unident_FC@20% 由 2W_Forced 23.3%、2W_DropReNorm 19.2% 与 2W_Shared2IUT 14.3% 彻底清零至 0.0%，"
        f"相对 2W_Shared2IUT {jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_UnidFC20_pp','CI95_UnidFC20_Lo','CI95_UnidFC20_Hi')}，21/21 胜，并恢复精确守恒 [2W_Shared2IUT 最大误差 0.84]；"
        f"PureWithin_WTop20 由 52.3% 升至 100.0%，{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_DropReNorm','Delta_WTop20_pp','CI95_WTop20_Lo','CI95_WTop20_Hi')}；"
        f"独立分层 OLS Indep_WTop20 由 30.7% 升至 40.3% [{jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_DropReNorm','Delta_IndepWTop20_pp','CI95_IndepWTop20_Lo','CI95_IndepWTop20_Hi')}，21/21 胜]，"
        "但略低于 2W_Shared2IUT [44.9%，Δ = −4.5 pp，差异不显著]；而 2W_DropReNorm 在名义 FDR≤0.05 下误报 190/716 例不可辨识基因且 FAR@10% 达 92.3%）。"
        "三项运行权衡同步界定了 S_insuff 的边界（附图 S6C–D；附表 S51、S53）：（1）CD14_Mono 上因 436 个组成基因占据联合前 20% 名额，PureWithin_Rec20 "
        "由 60.5%/52.3% 降至 29.1%，但纯状态内排序 WTop20 达 100.0%；（2）受控高方差单臂区室中，名义 BH FDR≤0.05 召回率明显收缩（Plasmablast "
        "71.0% [2W_Forced] / 74.5% [2W_DropReNorm] → 56.7% [2W_Shared2IUT 61.3%]；RBC_CD235ab 77.0%/72.4% → 11.9% [12.8%]；CD14_Mono 37.2%/81.4% → 0.0% [1.2%]），"
        "体现了共享态单纯形稀释与 Y_d^unident 纳入 Berger IUT 以召回换零漏报的取舍；（3）全部五种冻结 RNA 迁移模型下（附表 S53），在 52,500 个健康细胞规模下仅需约 0.019% "
        f"跨谱系误分即可满足 ≥2 健康供者各 ≥2 细胞且总计 ≥10 细胞，致 N_Sinsuff_Triggered = {max_sins_rna}（OpenKit RNA Unident_FC@20% 维持 {ok_rna_u20:.1f}%），"
        "表明大对照规模（n_ctrl ≥ 20）下 O(1) 绝对支持门槛易受微量 RNA 串漏击穿。"
    )

    return [
        ("独立真实人类队列上的三分解（S_insuff）与强制及可弃权两分解基线直接验证", p1),
        (None, p2),
    ]


META_ZH = {
    "article_type": "方法论文  |  开放获取（英文原稿完整中文译本）",
    "journal_tag": "OpenKit — 完整中文学术译本（对照 Genome Biology 规范）",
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
    "在多供者单细胞队列中，当患病组织存在参考图谱未涵盖的细胞状态或跨测序平台偏移时，将细胞组成偏移与状态内固有转录变化分离常告失效。"
    "本文提出 OpenKit（openkit-sc），整合全转录组文库 CP10K 归一化、数据集内按基因列标准化的球面分布外（OOD）门控、"
    "供者和谐化多簇 OOD 细分、对缺乏双臂供者支持状态（S_insuff）的显式隔离，以及任意协变量下的精确三分解守恒恒等式（≤1.24×10⁻¹⁴）。"
    "在涵盖 9 套人类基准体系（17 个公开数据集、10 套测序队列、340 名去重供者、1,279,832 个细胞）的系统评测中，OpenKit 取得 14 种参考锚定方法最低的九情景平均误归因率（12.48%），"
    "将骨髓谱系缺失误差由单箱 24.6% 压降至 0.31%（多线程总榜 0.9%），将骨髓端到端 RNA 新发状态误归因减半（13.6%→6.8%），在受控固定 192-ADT CD14 单核细胞标签下将其清零"
    "（23.3%→0.0%，以名义 FDR 召回为权衡），并在 214k PBMC 上仅耗时 33 秒纯 CPU 明确了高覆盖适用边界。"
)

# Strictly ordered Table 1 -> 2 -> 3 -> 4 -> 5 matching English manuscript!
TABLES_ZH = {
    "Table_1": {
        "title": "表 1. 经过完整审计的人类单细胞基准与临床验证队列清单（17 个公开数据集构成的 9 套人类基准体系 / 10 套测序队列，1,279,832 个质控细胞，340 名去重供者）。",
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
            ["人类脊柱 IVDD 图谱（9队列）‖", "临床压力测试", "10x 3' scRNA / snRNA", "374,508", "54", "预锁定 GSE230809 + GSE153066", "~Deg+Age(+Sex)"],
            ["全部审计数据总计", "9 套体系 / 10 套队列", "4 种测序平台（含 snRNA）", "1,279,832", "340§", "4纯ADT + 3回顾外部 + 脊柱临床", "定理2精确守恒"],
        ],
        "footnote": "§供者去重说明：第 1 行（10x 3' 参考）与第 8 行（10x 5' Day 0/Day 2 疫苗）均源自 Hao 等 GSE164378 [23] 的同一批 8 名志愿者（P1–P8），10 行供者人次之和为 348，扣除重叠的 8 名志愿者后精确为 340 名去重供者（跨越 17 个公开数据集构成的 9 套人类基准体系 / 10 套测序队列；脊柱为 7 发现 + 2 外部共 54 名独立供者）。*标记为预锁定回顾性外部验证队列（第 7 行：Binvignat 等 [57]，CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b）。†标记为建模前时间戳锁定的盲态外部验证队列（盲态协议 SHA256 = ffca4b46...、独立 S_insuff 协议 SHA256 = 1a6f46ab...；纳入 Cambridge 与 Newcastle 共 96 名 ADT+ 基线供者，每供者 ≤2,500 细胞；GSE228597 因 100% 病例–批次共线性已于建模前排除）。协议第 3 节以 CrossSite 为主标签而第 5 节以 CanonicalGate（100% 纯抗体规则、零作者标签；两套一致率 68.55%）指定主终点，正文并列完整报告两套结果。‖脊柱 IVDD 含 7 个手术 10x 3' scRNA 发现队列、手术 scRNA 外部队列 GSE153066 及尸体髓核 GSE230809（10x 3' 解离，详见方法）。全部输入 SHA256 清单见附表 S45。"
    },
    "Table_2": {
        "title": "表 2. 预设 10% 与 20% 覆盖率下配对供者 / 删组刀切法 95% 置信区间对比（负值表示 OpenKit 更优；除固定上游预测行§外均为每块对称重跑）。",
        "headers": ["验证队列 / 情景（重抽样设计）", "对比基线方法", "ΔFAR@10%（95% CI，pp）", "ΔFAR@20%（95% CI，pp）", "ΔAURC（95% CI）", "胜出子集（AURC）"],
        "rows": [
            ["Wilk Seq-Well 13d（留一供者）", "Harmony 3-Way", "−7.00 [−36.25, +22.25]", "−9.00 [−57.59, +39.59]", "−0.0495 [−0.3074, +0.2084]", "12/13"],
            ["Wilk Seq-Well 13d（留一供者）", "Scanpy 3-Way§", "−8.67 [−31.22, +13.88]", "−9.50 [−54.71, +35.71]", "−0.0583 [−0.2830, +0.1664]", "12/13"],
            ["Wilk Seq-Well 13d（留一供者）", "CellTypist 3-Way", "−3.67 [−17.61, +10.27]", "−4.66 [−23.71, +14.39]", "−0.0253 [−0.1085, +0.0579]", "13/13"],
            ["Wilk Seq-Well 13d（留一供者）", "scPoli OpenOOD§", "−3.00 [−23.22, +17.22]", "−5.83 [−41.39, +29.73]", "−0.0240 [−0.1970, +0.1490]", "11/13"],
            ["Wilk Seq-Well 13d（留一供者）", "全队列伪体 PB", "−49.67 [−127.52, +28.18]", "−40.83 [−119.01, +37.35]", "−0.2599 [−0.7720, +0.2522]", "13/13"],
            ["GSE155673 12d（留一供者）", "Harmony 3-Way", "−15.33 [−112.22, +81.56]", "−14.33 [−100.01, +71.35]", "−0.1134 [−0.6369, +0.4101]", "9/12"],
            ["GSE155673 12d（留一供者）", "CellTypist 3-Way", "−13.67 [−79.89, +52.55]", "−14.67 [−69.09, +39.75]", "−0.1156 [−0.4221, +0.1909]", "12/12"],
            ["GSE155673 12d（留一供者）", "scPoli OpenOOD§", "−16.33 [−54.90, +22.24]", "−18.17 [−46.88, +10.54]", "−0.1072 [−0.2454, +0.0310]", "12/12"],
            ["GSE155673 12d（留一供者）", "scANVI OpenOOD§", "+6.67 [−8.45, +21.79]", "+5.17 [−5.14, +15.48]", "+0.0220 [−0.0238, +0.0678]", "1/12"],
            ["MARS-seq 66d*（22×3供者块）", "Harmony 3-Way", "0.00 [0.00, 0.00]", "0.00 [0.00, 0.00]", "−0.0017 [−0.0385, +0.0351]", "15/22"],
            ["MARS-seq 66d*（22×3供者块）", "CellTypist 3-Way†", "0.00 [−12.21, +12.21]", "0.00 [−12.47, +12.47]", "−0.0267 [−0.2234, +0.1700]", "19/22"],
            ["Liu COVID 46d*（23×2供者块）", "Harmony 3-Way", "0.00 [−3.12, +3.12]", "−1.16 [−6.91, +4.59]", "−0.0056 [−0.0231, +0.0119]", "19/23"],
            ["Liu COVID 46d*（23×2供者块）", "CellTypist 3-Way†", "−1.00 [−8.09, +6.09]", "−2.16 [−16.87, +12.55]", "−0.0197 [−0.1119, +0.0725]", "17/23"],
            ["RA 外周血 36d*（18×2供者块）", "Harmony 3-Way", "−0.33 [−21.18, +20.52]", "−3.83 [−15.85, +8.19]", "−0.0092 [−0.0453, +0.0269]", "17/18"],
            ["RA 外周血 36d*（18×2供者块）", "CellTypist 3-Way†", "+1.67 [−15.26, +18.60]", "−3.00 [−16.69, +10.69]", "−0.0028 [−0.0336, +0.0280]", "15/18"],
            ["纯39-ADT缺失（留一供者）", "Harmony 3-Way", "−7.39 [−46.35, +31.57]", "+0.18 [−28.53, +28.89]", "−0.0066 [−0.1495, +0.1363]", "10/12"],
            ["纯39-ADT缺失（留一供者）", "scPoli OpenOOD§", "−5.28 [−43.55, +32.99]", "−2.82 [−18.61, +12.97]", "−0.0111 [−0.0918, +0.0696]", "10/12"],
            ["纯39-ADT缺失（留一供者）", "scANVI OpenOOD§", "+3.52 [−47.99, +55.03]", "+10.39 [−30.58, +51.36]", "+0.0466 [−0.1498, +0.2430]", "1/12"],
            ["E-MTAB CanGate‡（纯抗体）", "scANVI OpenOOD§", "+1.33 [−4.55, +7.21]", "+1.00 [−3.68, +5.68]", "+0.0089 [−0.0065, +0.0243]", "0/21"],
            ["E-MTAB CanGate‡（纯抗体）", "scAdam OpenOOD§", "+2.00 [−8.03, +12.03]", "+1.84 [−3.63, +7.31]", "+0.0080 [+0.0009, +0.0151]", "0/21"],
            ["E-MTAB CanGate‡（纯抗体）", "scAdam 1-Bin§", "+7.33 [−3.33, +17.99]", "+6.00 [−2.16, +14.16]", "+0.0423 [+0.0045, +0.0801]", "0/21"],
            ["E-MTAB CanGate‡（纯抗体）", "OpenKit 1-Bin", "+5.67 [−3.52, +14.86]", "+4.34 [−4.75, +13.43]", "+0.0250 [−0.0036, +0.0536]", "0/21"],
            ["E-MTAB CanGate‡（纯抗体）", "Harmony 3-Way", "+5.33 [−8.30, +18.96]", "+5.67 [−7.68, +19.02]", "+0.0306 [−0.0314, +0.0926]", "0/21"],
            ["E-MTAB CanGate‡（纯抗体）", "全队列伪体 PB", "+11.33 [−7.06, +29.72]", "+8.34 [−4.00, +20.68]", "+0.0526 [−0.0162, +0.1214]", "0/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "scANVI OpenOOD§", "+1.00 [−4.36, +6.36]", "0.00 [−3.55, +3.55]", "+0.0019 [−0.0033, +0.0071]", "0/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "scAdam OpenOOD§", "+2.00 [−7.15, +11.15]", "+1.50 [−2.88, +5.88]", "+0.0016 [−0.0062, +0.0094]", "0/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "scAdam 1-Bin§", "+5.33 [−4.15, +14.81]", "+1.34 [−3.53, +6.21]", "+0.0012 [−0.0212, +0.0236]", "9/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "OpenKit 1-Bin", "+4.33 [−3.68, +12.34]", "+1.34 [−5.01, +7.69]", "+0.0019 [−0.0087, +0.0125]", "0/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "全队列伪体 PB", "+3.00 [−9.64, +15.64]", "−2.16 [−13.17, +8.85]", "−0.0196 [−0.0747, +0.0355]", "21/21"],
        ],
        "footnote": "表中逐字报告无截断正态近似刀切法 95% CI（点估计 ± 1.96 × SE_jack）；在 n = 12–13 小样本上非光滑前 k 排名波动可使无约束正态近似区间超出 ±100 pp。*预锁定回顾性外部队列采用分层删组刀切法（22×3d MARS-seq、23×2d Liu、18×2d RA）。†全部三项回顾性外部队列中，OpenKit、Harmony 与 CellTypist（majority_voting=True）均在每一块内从零重跑（附表 S37–S39）。‡时间戳锁定盲态 E-MTAB-10026（96 供者、21 中心×状态块；附表 S46–S47）：并列呈现纯抗体规则 CanonicalGate（协议§5）与 CrossSite（协议§3；一致率 68.55%）；所有 ΔFAR@10% 区间均跨越 ±2 pp 实用等效带，而 CanonicalGate 下对 scAdam 1-Bin 与 scAdam OpenOOD 的 ΔAURC 区间严格大于 0。§固定上游预测对照（各队列 GPU scANVI、scPoli、scAdam 及 LOO-13 中逐细胞 Scanpy）切片复用全队列细胞预测、仅每块重算定理 2，而 OpenKit、1-Bin、Closed、Harmony 与 CellTypist 均每块重跑迁移与聚类。"
    },
    "Table_3": {
        "title": "表 3. 全部 16 种统一对齐方法在九个高信号基准情景下的零缺失值（Zero-NaN）总评测计分板（按九情景平均 FAR@10% 排序）。",
        "headers": ["方法名称", "方法架构", "平均 FAR@10%", "平均 FAR@20%", "平均 AURC", "BMMC 缺失16 (FAR@10%)", "BMMC 完整10 (FAR@10%)", "Wilk SeqWell (FAR@10%)", "GSE155673 12d (FAR@10%)", "Liu 46d (AURC)", "RA自然 (AURC)"],
        "rows": [
            ["OpenKit", "开放集三分解 CPU", "12.48%", "21.18%", "0.3952", "0.9%", "7.5%", "2.3%", "15.0%", "0.2788", "0.5639"],
            ["kNN Nbhd DE", "无参考 kNN 邻域", "12.66%", "20.80%", "0.3920", "0.4%", "7.0%", "4.0%", "17.0%", "0.2879", "0.5920"],
            ["scANVI OpenOOD", "GPU 深度开放集", "13.06%", "22.46%", "0.4016", "2.9%", "5.4%", "3.0%", "8.3%", "0.2775", "0.5756"],
            ["scANVI 1-Bin", "GPU 深度单箱未知", "14.09%", "23.33%", "0.4076", "7.5%", "5.4%", "3.7%", "11.3%", "0.2787", "0.5760"],
            ["scPoli Closed", "GPU 深度闭集", "14.59%", "24.28%", "0.4157", "5.3%", "7.6%", "1.0%", "20.0%", "0.2763", "0.5712"],
            ["scPoli 1-Bin", "GPU 深度单箱未知", "15.14%", "24.37%", "0.4209", "6.6%", "8.1%", "19.7%", "8.3%", "0.2769", "0.5709"],
            ["scPoli OpenOOD", "GPU 深度开放集", "15.79%", "25.38%", "0.4234", "3.6%", "7.5%", "5.3%", "31.3%", "0.2844", "0.5724"],
            ["Simple 1-Bin", "单箱未知三分解", "15.87%", "25.24%", "0.4237", "24.4%", "8.3%", "4.3%", "11.0%", "0.2743", "0.5715"],
            ["Harmony 3-Way", "闭集三分解", "16.26%", "25.81%", "0.4241", "4.5%", "8.0%", "9.3%", "30.3%", "0.2844", "0.5731"],
            ["CellTypist 3-Way", "闭集三分解", "16.68%", "26.80%", "0.4348", "14.1%", "10.2%", "6.0%", "28.7%", "0.2985", "0.5667"],
            ["Hard LogReg", "闭集三分解", "17.71%", "27.42%", "0.4346", "15.1%", "8.8%", "2.7%", "31.0%", "0.2731", "0.5729"],
            ["SingleR 3-Way", "闭集三分解", "18.61%", "28.35%", "0.4420", "15.0%", "4.4%", "6.7%", "38.7%", "0.2775", "0.5671"],
            ["scANVI Closed", "GPU 深度闭集", "18.91%", "28.24%", "0.4370", "14.5%", "8.8%", "3.0%", "37.3%", "0.2749", "0.5746"],
            ["Scanpy 3-Way", "闭集三分解", "19.26%", "28.56%", "0.4394", "13.4%", "11.4%", "11.0%", "30.0%", "0.2734", "0.5765"],
            ["RefPCA-Uncal", "未校准参考PCA", "20.55%", "28.52%", "0.4358", "11.2%", "9.4%", "10.3%", "10.7%", "0.3041", "0.6317"],
            ["全队列伪体 PB", "总效应参考下界", "39.28%", "46.25%", "0.5630", "69.5%", "68.7%", "52.0%", "49.3%", "0.2876", "0.5790"],
        ],
        "footnote": "全部 16 种方法共享完全一致的全转录组 CP10K 输入、供者设计矩阵以及（全部 14 种参考锚定方法）统一的定理 2 三分解 EB-IUT 后端。“全队列伪体 PB”作为朴素未分层组织级参考下界；“RefPCA-Uncal”为未校准参考 PCA 消融基线（见方法）。均值跨越全部九个高信号情景：（1）BMMC_Omit16、（2）BMMC_Comp10、（3）BMMC_Emerg4、（4）GSE155673_12d、（5）Wilk_SeqWell_13d、（6）MARSseq_66d、（7）Liu_5P_46d、（8）RA_Natural_36d 与（9）RA_Omit_36d（完整 16×10 矩阵见附表 S32–S34 及附图 S1A、S2）；稀疏信号对照 GSE164378（N_TruePos = 85/3,000）单独报告于图 6A 与附表 S24。"
    },
    "Table_4": {
        "title": "表 4. 纯 CPU 耗时拆分（一次性参考模型拟合 vs 后拟合查询扩展性）、定理 2 守恒审计与方法选型指南。",
        "headers": ["评测 / 运行阶段", "数据规模 / 设计公式", "耗时 / 守恒误差", "适用解释与方法边界"],
        "rows": [
            ["一次性参考模型拟合", "10,000 Liu 细胞 × 1,200 HVG", "9.36 s（每套参考仅拟合一次）", "拟合后可无限复用于任意查询队列（附表 S42）"],
            ["一次性参考模型拟合", "15,916 Hao PBMC × 1,200 HVG", "14.95 s（每套参考仅拟合一次）", "4 折供者分组交叉验证温度校准与汇总 q_ref"],
            ["后拟合查询：5,000 细胞", "3k 基因, 46d (~COVID+Age+Sex)", "0.352 s；β 误差 = 5.55 × 10⁻¹⁶", "迁移 + OOD 门控 + 聚类 + 定理 2 EB-IUT"],
            ["后拟合查询：20,000 细胞", "3k 基因, 46d (~COVID+Age+Sex)", "1.217 s；β 误差 = 7.77 × 10⁻¹⁶", "单节点 CPU（供者误差 5.77 × 10⁻¹⁵）"],
            ["后拟合查询：40,000 细胞", "3k 基因, 46d (~COVID+Age+Sex)", "2.322 s；β 误差 = 8.88 × 10⁻¹⁶", "严格线性 O(N)（斜率 0.59 秒/万细胞）"],
            ["后拟合查询：80,000 细胞", "3k 基因, 46d (~COVID+Age+Sex)", "4.693 s；β 误差 = 1.55 × 10⁻¹⁵", "零 GPU 依赖（供者误差 2.22 × 10⁻¹⁴）"],
            ["盲态 96 供者全流程", "214,362 PBMC (~COVID+Site+Sex+Age)", "32.6 s 单线程 CPU（拟合 7.5 s）", "快于 GPU scANVI 4.4×、快于 scPoli 52.6×"],
            ["纵向配对设计守恒验证", "49.1k 细胞, 8×2 (~Day2+Donor)", "β 误差 = 1.85 × 10⁻¹⁵；0 调用", "稀疏信号（85 TP）：依据 FDR 决策而非强行前10%"],
            ["脊柱 IVDD 协变量守恒验证", "GSE230809 (~Deg+Age) / GSE153066 (+Sex)", "β 误差 = 6.99 × 10⁻¹⁵ / 1.24 × 10⁻¹⁴", "核查协变量正性；n ≤ 16 时审慎界定为探索性候选"],
            ["谱系缺失或跨平台偏移", "BMMC、Seq-Well、MARS-seq、RA", "OpenKit 距离门控 0.00%–1.65%", "首选 OpenKit（同平台有 GPU 可对照 scANVI OpenOOD）"],
            ["高覆盖参考 / 无参考探索", "BMMC Comp10、E-MTAB >92% / 无图谱", "Comp10 7.5% / kNN 0.3920", "完备参考 SingleR/1-Bin/闭集更低；kNN 无具名三分解"],
        ],
        "footnote": "全部 CPU 耗时测试在单节点常规 CPU 核上使用冻结版本 openkit-sc（SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29；附表 S41–S42、S45–S46）完成。E-MTAB-10026 中 7.5 s 参考拟合相对 15,916 细胞 14.95 s 源于盲态队列采用较小共享基因与子采样参考矩阵。"
    },
    "Table_5": {
        "title": "表 5. 冻结核心代码 openkit-sc 逐行核对参数规范、复现核验范围及统计 IUT 与评测真值规则对照表。",
        "headers": ["算法模块 / 协议层级", "冻结代码位置", "精确参数与算法实现规范", "审计核验与方法边界"],
        "rows": [
            ["五头校准迁移集成（G1–G5）", "transfer.py:87–245", "G1 未中心化行L2余弦；G2 数据集内按基因列(axis=0)跨细胞z-score([−8,8])后行L2余弦；G3 列z球面PCA L2逻辑回归(C=2.0, ≤40 PCs)；G4 列z球面PCA双层MLP(64,32, α=0.01, ≤80轮)；G5 参考标准化PCA逻辑回归(C=0.5)；G3–G5 均以 ≤1.5 万均衡参考细胞训练", "min(n_ref_d, 4) 折供者外 NLL 温度校准 T_g；w_ref = clip((agree−0.55)/0.30, 0, 1)×0.20"],
            ["球面 OOD 距离门控", "transfer.py:235–364", "d_cos = 0.5(1−cos_PCA) + 0.5(1−cos_G2)；汇总供者外 98 百分位 q_ref；尾部倍率 z_ref = max((q_ref−m_ref)/MAD_ref, 2.0)", "高置信查询锚点 A={max p_ens≥0.70}，|A|≥200 且开启重中心化时 τ_query = max(q_ref, m_anc+z_ref·MAD_anc)；全体查询联合 OOD：d_cos>τ_query 或 max p_ens<0.55"],
            ["组盲供者和谐化 OOD 亚群", "pipeline.py:28–76", "触发门槛 min_ood_cells = 100；取 OOD 内前 min(800, G) 高离散基因；TruncatedSVD n_pc = min(15, n_ood−1, n_hvg−1)；供者 Harmony（8轮）", "nc = min(4, max(1, n_ood // 200)) 经 MiniBatchKMeans（n_init=5, batch=2048）划分；OOD < 100 细胞时 K_open = K_ref"],
            ["双臂支持判定与尺度归一", "inference.py:320–466", "S_shared 需双臂总细胞权重均 ≥ 10.0、组平均比例 ≥ min_group_prop 且每臂至少 min(2, n_arm) 名供者各贡献 ≥ 2.0 细胞；s_pool(g) = mean_d(e_d(g)) + 0.1", "供者级逐点恒等式 Y_d^tot = (e_d−E_0)/s_pool ≡ Y_d^shift + Y_d^within + Y_d^unident；共用 OLS 投影 P_X = (X^T X)^+ X^T"],
            ["统计主导性交并检验（1× IUT）", "inference.py:482–523", "对配对供者线性对比 Y_wi ± Y_sh（及 Y_wi ± Y_unid）检验严格 1× 幅度主导 |β_within| > max(|β_shift|, |β_unident|)", "活跃基因（mean e_d > 0.05）上经 Smyth EB 调节 t 直接计算 p_dom,within = clip(2·min(p_w,pos, p_w,neg), 0, 1) 并行 BH-FDR（无额外外层 max 步）"],
            ["评测参考真值标注器", "inference.py:730–745", "独立评测裕度（mag_thresh = 0.15）：Comp/Within 需 ≥ 0.15 且 > 1.5× 其余项；Unident 需 ≥ 0.15 且 > 1.25×；Null 均 < 0.075", "同一线性 CP10K 估计量上的独立 1.5×/1.25× 评测裕度（审计上游路由保真度，并由附图 S6 独立分层 OLS Indep_WTop20 佐证）"],
            ["并列安全风险–覆盖与零调用", "inference.py:805–878", "按置信度稳定 mergesort 降序，相同得分块取精确块均值；5%–100% 覆盖 40 网格梯形积分 AURC", "当名义 BH FDR ≤ 0.05/0.10 检出 N_Called = 0 时，经验 FAR 明确记为 N/A（绝不绘于 0%）"],
            ["输入哈希与复现核验范围", "附表 S45；S37–S39", "单线程 BLAS（1/1/1/1）：随包真实骨髓 Fold A 核验样本实测数组级逐比特一致（d_cos 与 p_ens max|diff|=0.0）；锁定 Wilk seed=42 复跑实测指标一致（FAR_cov10 max|diff|=0.0）；40 行附表 S45 区分 Public_Raw_Input 与 Processed_Analysis_Object", "历史 16 方法全套基准未在单线程下重跑；回顾刀切法在每块内从零重跑 OpenKit、Harmony 与 CellTypist"],
        ],
        "footnote": "表内全部技术参数均逐行核对自冻结版本 openkit_sc 核心源码（transfer.py、inference.py、pipeline.py、baselines.py；复合 SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29）与 10 队列输入清单（附表 S45），归档于 https://github.com/babarose2023/openkit-sc 及 https://doi.org/10.5281/zenodo.24688734。"
    },
}

SECTIONS_ZH = [
    (
        "研究背景（Background）",
        [
            (
                None,
                "多供者单细胞 RNA 测序（scRNA-seq）实现了跨越数十至数百例人类个体的病例–对照转录组解析 [1–4]，但几乎每项队列研究均面临"
                "核心推断歧义：当基因在全组织水平呈现差异时，该信号究竟源于细胞状态内部固有转录调控、细胞类型比例偏移引起的"
                "组成混杂假象，还是源于缺乏某一组足够供者支持的不可辨识状态贡献？[5–8]。经典供者水平伪体差异表达（DE）工具（DESeq2、edgeR、"
                "limma-voom、muscat）有效抑制了细胞级伪重复 [5, 9–13]，但若将未分层的全队列伪体（Whole-cohort PB）对比直接视作状态内 DE，"
                "则必然混叠组成与状态内效应 [6, 14]。另一方面，差异丰度方法（scCODA、Milo、DAseq、MELD、sccomp）[15, 16, 18–20] 与 k 近邻（kNN）"
                "邻域 DE 工具（miloDE）[17] 分别检验比例或局部邻域表达，均无法在任意临床协变量下输出跨越具名生物谱系严格代数守恒的供者级会计恒等式。"
            ),
            (
                None,
                "常规参考锚定分析通常将查询细胞映射至健康参考图谱（Seurat、Harmony、Scanpy ingest、SingleR、CellTypist、Symphony、Azimuth、scArches、"
                "scANVI、scPoli 以及开放集未知细胞神经分类器 scAdam/scParadise [21–32]）后再行分层伪体差异分析。然而真实临床组织普遍打破闭集假设 [33–35]："
                "患病组织常含健康图谱未建模的粒细胞、血小板、红细胞、恶性浆细胞或病理新发间质亚群 [36–40]，闭集强制吸收会将谱系标志基因污染注入接收参考状态。"
                "即便像 scAdam [32] 这样的现代未知细胞分类器也止步于单细胞注释层面，尚未解决不对称双臂支持下的供者级基因归因。现有开放集方案受限于"
                "三项结构瓶颈：（1）经典二分法 Kitagawa–Oaxaca–Blinder 分解 [41–43] 在状态缺乏双臂供者支持时强行分摊不可辨识对比；"
                "（2）将拒识细胞合并进单一“Unknown”箱体会在箱内重新制造剧烈组成混杂；（3）跨平台偏移（10x 3' 至 Seq-Well、MARS-seq、10x 5' 或"
                "多批次临床血液）扭曲参考主成分分析（PCA）空间欧氏距离，诱发分布外（OOD）距离门控饱和 [44–46]。此外，临床队列普遍伴随年龄、性别、批次或纵向配对混杂，"
                "事后拼凑未校正估计会破坏守恒 [39, 47–49]，而仅在 RNA 衍生标签上评测易引发循环论证风险 [50, 51]。"
            ),
            (
                None,
                "本文提出开放集三分解线性每万计数（CP10K）会计框架 OpenKit（openkit-sc），在多供者 scRNA-seq 中建立显式可识别性边界，与分层计数伪体 DE 流程形成互补。"
                "框架整合全转录组 CP10K 归一化、显式分离缺乏双臂供者支持的状态（S_insuff）、含数据集内列标准化球面余弦距离门控 [52, 53] 与可选锚点重中心化的五头供者外校准迁移集成（G1–G5）、"
                "组盲供者和谐化多簇 OOD 亚群细分（≤ 15 PCs，零细胞丢弃），以及任意线性协变量设计下的精确三分解守恒恒等式（定理 1–2），并联合 Smyth 经验贝叶斯（EB）调节 t [54] 与 Berger 双侧 1× 交并主导性检验"
                "（IUT）[55]。因为共用线性投影下的精确守恒属于内部估计量恒等式而非生物学准确性的独立证明，我们在涵盖 17 个公开数据集构成的 9 套人类基准体系（10 套测序队列、扣除 GSE164378 3'/5' 重叠志愿者 P1–P8 后共 340 名去重供者）、"
                "1,279,832 个质控细胞的评测体系中，将 OpenKit 与 15 种 CPU/GPU 统一对齐方法（含未校准参考 PCA 消融基线 RefPCA-Uncal）——并在盲态 96 供者 192 表面蛋白抗体标签（ADT）CITE-seq 队列 [49, 56] 上额外对比 "
                "scAdam [32]——系统量化误归因率（FAR）、风险–覆盖曲线下面积（AURC）、名义 Benjamini–Hochberg（BH）假发现率（FDR）行为及实证适用边界（表 1；补充说明 S1–S7 与附图 S1–S6 见 Additional file 1；附表 S1–S56 见 Additional file 2；逐行参数规范见研究方法）。"
            ),
        ],
    ),
    (
        "研究结果（Results）",
        [
            (
                "开放集三分解架构、S_insuff 显式隔离与锁定单线程五种子同模型消融",
                "OpenKit 执行四阶段流程，输入为供者标注的健康参考图谱（K_ref 状态，零疾病标签）与配对任意供者设计矩阵 X = [1, cond, Z] 的多供者查询队列"
                "（图 1A；逐行核对参数见研究方法）。阶段 1 在筛选 H = 1,200 共享高变基因（HVGs）前依据全转录组总唯一分子标识符（UMI）计算全转录组 CP10K。阶段 2 通过五头供者外温度校准集成对查询"
                "细胞评分：G1 未中心化行 L2 归一余弦质心；G2 数据集内按基因列（跨细胞，axis = 0，截断 [−8, 8]）z-score 标准化后的行 L2 余弦质心；G3 与 G4 为基于数据集内"
                "按基因列 z-score 表达的球面 PCA（≤ 40 PCs）L2 逻辑回归与双层 MLP；G5 为参考标准化 PCA L2 逻辑回归，按 G1–G4 与 G5 的组盲一致度自适应融合权重 w_ref。"
                "球面余弦距离 d_cos 联合球面 PCA 与 G2 余弦距离，对照供者外汇总 98 百分位参考阈值 q_ref，并在高置信查询锚点集（max p_ens ≥ 0.70 且 |A| ≥ 200）上经 "
                "τ_query = max(q_ref, m_anc + z_ref · MAD_anc) 重中心化；全体查询联合 OOD 标记所有满足 d_cos > τ_query 或 max p_ens < 0.55 的查询细胞。阶段 3 在 "
                "N_ood ≥ 100 时对 OOD 细胞取前 ≤ 800 离散基因、≤ 15 PCs 经供者 Harmony 细分出 k_ood = min(4, max(1, floor(N_ood/200))) 个亚群（零细胞删除），并将所有状态"
                "依双臂供者支持划分为共享集 S_shared（双组总细胞权重均 ≥ 10.0、组平均比例 ≥ min_group_prop 且每组至少 min(2, n_arm) 名供者各贡献 ≥ 2.0 细胞）与 S_insuff。"
                "阶段 4 经共用普通最小二乘（OLS）投影应用定理 1–2，得到满足机器精度守恒的协变量校正估计 β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff)（≤ 1.24 × 10⁻¹⁴；附图 S1B），并联合 Smyth EB-t [54] 与 Berger 1× IUT [55] 完成主导分类。"
            ),
            (
                None,
                "图 1B 以概念示例阐明了病例独现新发状态 S3* 时为何必须引入第三项 S_insuff：对 S3* 独占标志基因（μ_S1 = μ_S2 = 0），因对照组缺失均值，经典二分法 "
                "Kitagawa–Oaxaca–Blinder 强行将总差异（+2.0）依锚点泄漏至虚假的组成偏移与状态内变化项（图中以示例分摊 +1.0 / +1.0 示意），而 OpenKit "
                "三分解恒等式将 S3* 精准隔离至 β̂_unident（S_insuff），保持 β̂_shift = β̂_within = 0 并干净弃权（对同时在共享态表达的基因，单纯形约束会在 β̂_shift 产生非零比例稀释，下文实证量化）。"
                "在人类骨髓单核细胞（BMMC）CITE-seq（GSE194122；90,261 细胞、9 供者、正交 134-ADT 真值）[58] 的 CaseOnly_EmergentState 缺失情景下，显式隔离 S_insuff 使 7 种迁移架构中的 5 种在 "
                "20% 覆盖下的不可辨识误归因率明显下降（Harmony 16.5% → 11.7%，CellTypist 15.8% → 10.8%，Scanpy 15.0% → 10.1%，Simple 1-Bin 17.6% → 12.7%，"
                "OpenKit 腰斩：14.3% → 7.0%），而闭集 SingleR（15.8% → 15.8%）与 Hard LogReg（16.4% → 16.4%）因对照组误分渗漏几乎无变化（图 1C；附表 S1；同一 4 情景在单线程统一 t_dom 四方法审计中为 2W_Forced 13.6% → OpenKit 三分解 6.8%，见附表 S55）。"
            ),
            (
                None,
                "为消除跨模型家族混杂并评估多种子稳定性，我们在确定性单线程 BLAS 环境下（研究方法；附表 S45），于同一套已拟合 OpenKitTransferModel 内系统评测四项 2×2 因子组合（enable_anchor_recenter ∈ {False, True} × OOD 路由 ∈ {1-Bin_Unknown, MultiCluster_OOD}）加无 OOD 闭集参照（Closed_NoOOD），覆盖全部 30 个 BMMC 组合（图 1D；附表 S43）以及跨平台 Wilk Seq-Well 与 GSE155673 的五个随机种子（{42, 101, 202, 303, 404}；图 1E；附表 S44）。"
                "在单线程锁定 BMMC 16 缺失组合（Fold A / Fold B FAR@10%；图 1D）中：Closed_NoOOD 误差为 30.1% / 0.2%（两折均值 15.1%，AURC 0.4137）；单箱 1-Bin Unknown 因混叠缺失髓系与 B 细胞令误差恶化至 44.0% / 5.3%（锚点关，均值 24.6%）与 44.2% / 5.0%（锚点开，均值 24.6%，AURC 0.5028）；而供者和谐化多簇 OOD 将误差压低至 1.0% / 0.2%（锚点关，均值 0.56%）与 0.5% / 0.2%（锚点开 = 完整 OpenKit，两折均值 0.31%，AURC 0.3164）。在 16 方法多线程 BLAS 基准中（图 2C；附表 S4），max p_ens = 0.55 边界附近微量浮点扰动令 Fold A 位于 1.5%（两折均值 0.9%），仍较 1-Bin Unknown（43.2% / 5.5%）低逾 27 倍。"
                "图 1E（附表 S44）配对轨迹呈现了 Wilk Seq-Well 锚点重中心化的收益与权衡：开启锚点在 5/5 种子一致将球面距离门控降低 13.0 倍（23.10 ± 0.22% → 1.77 ± 0.18%，区别于相对 RefPCA-Uncal 73.50% 的 44 倍总降幅）、将全体查询联合 OOD 降低逾半（27.29 ± 0.21% → 12.22 ± 0.55%），并改善单箱 1-Bin FAR@10%（7.53 ± 0.56% → 4.87 ± 0.51%，AURC 0.439 → 0.382）；但在多簇分支中，开启锚点在 5/5 种子令 Seq-Well FAR@10% 由 1.27 ± 0.28%（AURC 0.364）升至 2.87 ± 0.61%（AURC 0.378，略高于虚线参照 Closed_NoOOD 的 2.53 ± 0.22%），表明锚点重中心化有效缓解距离饱和，而最终归因误差取决于队列与路由。在同平台 GSE155673（附表 S44）中，OOD 门控将闭集误差降低逾半（30.8% → 12.9% 自然；34.4% → 12.8% 多谱系缺失），开启锚点在多簇自然缺失小幅改善（14.1% → 12.9%，AURC 0.373 → 0.369）并在多谱系缺失持平（12.9% vs 12.8%）。"
            ),
            (
                None,
                "在 BMMC 20 次均衡 4v4 全局零假设置换（60,000 检验；附图 S1C 完整无裁剪展示全部 20 次置换；附表 S3）中，状态内边际 p_within < 0.05 贴合名义 5%（4.91% ± 0.70% SEM），总对比（5.95% ± 1.12%）与组成项（6.67% ± 2.21%，三次置换达 24.0%–31.7%）呈有限样本离散，Berger 1× IUT 保守（0.65% ± 0.22%），名义 BH FDR ≤ 0.05/0.10 假发现率为 0.00%（对照 RefPCA-Uncal 启发式 Score > 2.0 的 1.52% ± 0.30%）。"
                "为检验存在真实组成与单臂偏移时的误归因，我们在真实 96 供者 E-MTAB-10026 比例与协变量（~COVID+Site+Sex+Age_z）上开展了 20 次已知注入半合成误归因压力测试（80% 未注入 δ_within ≡ 0 基因 + 20% 1.45× 状态内注入基因；研究方法；附表 S56；明示 CD14_Mono 机制下 33–52/600 个注入基因未达严格 1× IUT 主导定义，且 Whole-cohort PB 检验的是总表达而非状态内主导）：在病例单臂 Plasmablast 下，OpenKit 在名义 BH FDR ≤ 0.05 调用中的未注入经验假发现比例（FDP）为 0.37%（1.9 次/轮，注入检出率 83.67%），接近 2W_Shared2IUT（0.51% / 84.48%），而 Whole-cohort PB 达 6.46%（39.8 次/轮）；在主谱系 CD14_Mono 下，OpenKit 与 2W_Shared2IUT 在全部 20 次重复中均调用 0.0 个未注入基因（0.00% FDP 对 Whole-cohort PB 34.12% / 271.9 次/轮），对应注入信号检出率分别为 32.07% 与 47.67%。全文严格区分名义 BH 阈值与相对参考归因标签计算的经验 FAR。"
            ),
            (
                "人类骨髓按外折分层的受控多供者谱系缺失与同标尺完备参考对照",
                "在 BMMC GSE194122 上，细胞真值严格由 134 种表面蛋白抗体（中心对数比，CLR）构建，而所有 16 种方法仅见 RNA 计数并在跨中心未见供者外折上评测（Fold A：测试供者 D6–D9；Fold B：测试供者 D2–D5）[58]。"
                "在 Fold A 同时省略髓系与 B 细胞（n = 4,515 未见细胞；图 2A–B）时，OpenKit 将 78.5% 的缺失 B*（n = 419）路由至 OOD_3，将 66.7% 的缺失 Myeloid*（n = 1,576）路由至 OOD_1（50.8%）+ OOD_4（15.9%，另有 28.0% 溢出至转录相近的 HSPC），同时保持已建模红系（92.7%）、HSPC（92.1%）与 NK（85.0%）的高对角纯度；因 CD4 mRNA 捕获稀疏使缺乏表面抗体时的初始 CD4 T（n = 924）与 CD8 T（n = 236）难以单靠 RNA 区分，其中 42.2% 与 43.2% 因低于 max p_ens = 0.55 被划入 OOD_2——该良性 OOD 假阳性划分在保留状态内归因精度的同时反映了 RNA 与蛋白标签间的分辨率差异。"
            ),
            (
                None,
                "将受控缺失情景（图 2C；16 组合）与完备参考情景（图 2E；10 组合）以相同 FAR@10% 指标、0–50% 横轴标尺与 10 方法排序上下对齐展示（附表 S4–S5）。在跨中心偏移显著的 Fold A 缺失情景中（图 2C），OpenKit 取得 1.5% FAR@10%（AURC 0.3636），明显低于同批 RTX 5090 GPU scANVI OpenOOD（5.7%，3.8×）、GPU scPoli OpenOOD（7.2%，4.8×）、Harmony 三分解（8.7%）、scPoli Closed（10.5%）、RefPCA-Uncal（16.9%）、CellTypist（27.8%）、scANVI Closed（28.3%）、SingleR（29.6%）、Simple 1-Bin（43.2%）与全队列伪体 PB（68.3%），仅次于无参考 kNN Nbhd DE（Fold A 0.8% / Fold B 0.0%，均值 0.4%；附表 S33）。在 Fold B 上现代方法均逼近零误报（0.1%–0.6%，OpenKit 0.3% CPU / 0.1% GPU），而 Simple 1-Bin（5.5%）、RefPCA-Uncal（5.4%）与全队列伪体 PB（70.7%）仍失效。在 10%–50% 覆盖风险曲线（图 2D）上，OpenKit 在困难跨中心 Fold A 处于参考锚定方法最低曲线，而在 Fold B 与现代方法高度收敛（Harmony 3-Way 0.25%–29.53% 与 scANVI OpenOOD 略低于 OpenKit 的 0.29%–29.95%）。在零缺失完备参考对照中（图 2E），OpenKit（Fold A 10.7% / Fold B 4.3%，均值 7.5%，AURC 0.361）与 scPoli OpenOOD（10.7% / 4.3%）、scPoli Closed（10.8% / 4.4%）、Harmony（11.7% / 4.3%）及 CellTypist（9.1% / 11.3%）相当，而 SingleR（4.3% / 4.5%，均值 4.4%，AURC 0.351）、scANVI OpenOOD（5.4%，AURC 0.351）、scANVI 1-Bin（5.4%）与 kNN（7.0%）取得更低 FAR@10%——印证 OpenKit 的决定性价值在于应对参考不完备与跨平台偏移，而非在完备同平台图谱上取代专用闭集映射器。"
            ),
            (
                "锚点重中心化球面门控抑制五组跨平台距离门控饱和与自然缺失归因",
                "将 10x 3' 健康外周血单核细胞（PBMC）参考（Hao 等，8 白细胞状态）[23] 迁移至 Wilk Seq-Well 微孔 COVID-19 队列（GSE150728；44,721 细胞、13 供者；作者注释参考归因）[36] 时，2×2 共用坐标 UMAP 网格（图 3A；分层 18,344 细胞展示缓存保留 100% 稀有及未建模谱系，标题标注全部 44,721 细胞精确触发率；OpenKit 联合 OOD 格区分距离门控已建模细胞 [深蓝，n = 149]、仅置信度门控已建模细胞 [天蓝，n = 1,191] 与未建模谱系 [橙]）清晰区分了距离饱和与置信度门控：未校准基线 RefPCA-Uncal 距离门控淹没 73.5% 的细胞（全体查询联合 OOD 76.1%），而 OpenKit 锚点重中心化球面门控将距离触发压低 44 倍至 1.65%（联合 OOD 12.1%；其中同模型锚点重中心化直接贡献 13 倍降幅，见图 1E 与附表 S44）。"
                "在全部五组跨平台迁移中（图 3B；附表 S6），距离门控触发均锐降：Seq-Well 73.50% → 1.65%、多批次类风湿关节炎（RA）外周血 52.00% → 1.49%、10x 5' Liu COVID 39.31% → 0.21%、板式 MARS-seq 20.46% → 0.00% 及纵向 5' 疫苗 3.27% → 0.61%（OpenKit 联合 OOD 14.66%，RefPCA-Uncal 联合未记录）。全体查询联合 OOD 在 Seq-Well（76.10% → 12.09%）、RA（64.59% → 27.52%）与 Liu 5'（44.80% → 19.96%）显著下降，而在稀疏板式 MARS-seq 骨髓瘤中经置信度门控（max p_ens < 0.55）由 54.95% 升至 71.61%，将恶性浆细胞与低 UMI 细胞路由至 OOD 亚群并令 AURC 由 0.0581 改善至 0.0395。在 Wilk Seq-Well 中，全部 4 个未建模谱系（RBC* 62.4%、Platelet* 38.3%、Granulocyte* 35.7%、γδ T* 21.2%）严格占据 OpenKit OOD 富集前四位（图 3C；附表 S7）。"
            ),
            (
                None,
                "在自然缺失队列 10% 与 20% 覆盖率的分栏留一供者刀切法森林图中（图 3D；表 2；附表 S8–S13；置信区间 CI 单位为百分点 pp），OpenKit 在 Wilk Seq-Well（AuthorCoarse13）取得 2.33% FAR@10%（#2/16）与 15.17% FAR@20%（AURC 0.3745，#4/16），优于 Harmony 3-Way（9.33% / 24.17%，12/13 AURC 胜）、Scanpy（11.00% / 24.67%，12/13）、CellTypist（6.00% / 19.83%，13/13）、GPU scPoli OpenOOD（5.33% / 21.00%，11/13）、RefPCA-Uncal（10.33% / 25.67%）与全队列伪体 PB（52.00% / 56.00%，13/13），与 GPU scANVI OpenOOD（3.00% / 15.00%）接近，落后于 GPU scPoli Closed（1.00% / 13.00%）；MarkerExcluded 基因上为 4.23% 对 Harmony 13.38%，AuthorFine20 上位列第 3/13 名（3.0%，落后于 CellTypist [1.0%] 与 scANVI OpenOOD [2.3%]，优于 Harmony [32.7%] 与全队列 PB [71.7%]；附图 S4B，scPoli 未测 Fine20）。"
                "在 12 供者 GSE155673（10x 3' COVID-19）[37] 上，OpenKit 取得 15.00% FAR@10%（#6/16）与 24.00% FAR@20%（AURC 0.376），领先 Harmony（30.33%，9/12）、CellTypist（28.67%，12/12）、GPU scPoli OpenOOD（31.33%，12/12）与全队列 PB（49.33%，12/12），而在该同平台 10x 3' 队列上 5 种方法点估计更低：GPU scANVI OpenOOD（8.33%，Δ = +6.67 pp [−8.45, +21.79]，1/12 胜）、scPoli 1-Bin（8.33%）、RefPCA-Uncal（10.67%）、Simple 1-Bin（11.00%）与 scANVI 1-Bin（11.33%）。分栏 [−60, +32] pp 森林图使 16 组区间中 10 组完全不截断（10% 覆盖 6/8、20% 覆盖 4/8），截断区间内联标注无约束正态近似精确上下界（完整区间见表 2）。"
            ),
            (
                "三大预锁定回顾性外部临床队列验证（148 名供者）与对称刀切法审计",
                "基于冻结版 openkit-sc，我们在三个未参与调参的大型临床队列（288,587 细胞、148 供者；作者注释参考归因；图 4A、C–D；附表 S14–S23、S37–S39）开展了预锁定回顾性外部验证。在回顾性外部队列 1（MARS-seq 66 供者多发性骨髓瘤，由 10x 3' BMMC 迁移）[38] 中，OpenKit 在完备 7 谱系参考下以 0.00% 经验 FAR 检出 613 个名义 BH FDR ≤ 0.05 基因（AURC 0.0395，总排名 #10/16），优于 GPU scPoli OpenOOD（0.0873，152 调用）、CellTypist（0.0662，0 调用）、RefPCA-Uncal（0.0581）、GPU scANVI OpenOOD（0.0549，1 调用）、SingleR（0.0435）与 Harmony（0.0412），而 9 种更简洁或闭集方法在此强状态内对比中 AURC 略低（0.0327–0.0394）。在 B 谱系缺失压力测试下（附图 S4A），OpenKit 保持 0.00% FAR 与 834 个名义 FDR ≤ 0.05 检出（AURC 0.0395，#9/13，优于 Scanpy [0.0415]、RefPCA-Uncal [0.0445]、CellTypist [0.0577] 与 scANVI OpenOOD [0.1003]，而含全队列 PB [0.0327]、Simple 1-Bin [0.0333]、Harmony [0.0340] 与 scANVI 1-Bin [0.0341] 在内的 8 种基线 AURC 更低）。"
            ),
            (
                None,
                "在回顾性外部队列 2（Liu 10x 5' v1 COVID-19，46 供者，~COVID + age + sex）[47] 中，OpenKit 相对全队列伪体 PB 显著改善名义 BH FDR ≤ 0.05 误归因控制并伴随明确召回权衡（图 4C–D；附表 S17–S20）：相较全队列伪体 PB（24.8% 经验 FAR，1,324 次调用中含 328 假阳性 [996 TP]，召回率 81.4%），OpenKit 将名义 FDR ≤ 0.05 经验 FAR 降低逾两倍至 11.5%，对应召回率 64.2%（887 次调用确认 785 个状态内 DE 基因；AURC 0.2788，#10/16），拦截了 68.9%（226/328）的全队列伪体假阳性调用，并正确排除 100%（8/8）纯组成偏移基因（NRGN、TPM4、LST1、CUX1、LYN、UNC119、MPP1、FAM110A；图 4D），同时未建模粒细胞（36.2%）与血小板（36.0%）位居 OpenKit OOD 富集前二（附表 S18）。图 4C 标出的全部 12 种方法表明，所有三分解架构均显著优于全队列 PB，而 GPU scANVI OpenOOD（11.0% FAR、64.3% 召回）在此队列上略微 Pareto 占优于 OpenKit。"
                "在回顾性外部队列 3（多批次 RA 自免外周血 36d，~RA + sex + stage + batch）[57] 中，OpenKit 在自然参考（AURC 0.5639，领先 CellTypist 0.5667、Harmony 0.5731、scANVI OpenOOD 0.5756、kNN 0.5920 与 RefPCA-Uncal 0.6317；FAR@10% 为 19.0%，#4/16 对 CellTypist 17.3%）与单核+B 缺失（0.5635）双情景均位列 16 方法第 1 名。在全部三个回顾性队列内每块从零重跑 CellTypist（majority_voting=True）、Harmony 与 OpenKit 的严格对称刀切法复审表明（22×3d MARS-seq、23×2d Liu、18×2d RA；图 4A；附图 S3A；表 2；附表 S37–S39），尽管 OpenKit 对 Harmony 与 CellTypist 保持多数块胜出（MARS-seq vs CellTypist ΔAURC = −0.0267，19/22；Liu vs CellTypist −0.0197，17/23；RA vs Harmony −0.0092，17/18），全部严格对称单队列 95% CI 均跨越 0，且在 Liu MarkerExcluded 上（附图 S3A）OpenKit 落后于固定上游的 Scanpy（+0.0053，0/23）与 SingleR（+0.0012，0/23）。"
            ),
            (
                "正交零 RNA 表面蛋白审计与盲态 96 供者 192-ADT 外部验证",
                "为最大限度降低 RNA 标志基因循环性，我们在 BMMC 134-ADT 之外进一步评测了两项零 RNA 表面蛋白（ADT）基准（图 4A–B、附图 S5；附表 S26–S27、S46–S50；第三项 54-ADT 稀疏配对对照随跨情景总评一并呈现）。第一，在 GSE155673（39-ADT，12 供者，MarkerExcluded 基因集；图 4B）中，真实多谱系缺失（Omit Mono+B+Plasmablast）下 OpenKit 取得 16.55% FAR@10%（#2/11），优于 Harmony 三分解（23.94%，10/12 AURC 胜）、CellTypist（24.65%，11/12）、GPU scPoli OpenOOD（21.83%，10/12）、scANVI Closed（25.35%）与全队列 PB（28.17%），而同平台 GPU scANVI OpenOOD 以 13.03% 领先（ΔFAR@10% = +3.52 pp [−47.99, +55.03]，1/12 胜；表 2）。相反，在缺乏 CD41 与 CD235a 的粗粒度 8 门控蛋白真值（Pure39ADT_Natural8Ref）下，所有开放集或邻域方法（OpenKit 31.3%、kNN 31.3%、scPoli OpenOOD 44.7%、scANVI OpenOOD 22.2%）均因状态粒度失配高于闭集 8 态分类器（Harmony 13.0%、scPoli Closed 9.5%）乃至全队列 PB（28.2%）。"
            ),
            (
                None,
                "第二，我们在具备全覆盖表面蛋白面板（含 CD41 血小板、CD235ab 红细胞、CD34 造血干祖细胞及 Vα7.2 MAIT 细胞）的独立队列上，按运行任何 RNA 模型前即时间戳锁定的协议实施了盲态外部验证（研究方法；补充说明 S5）。建模前资格审查剔除了 100% 病例–批次共线性的 GSE228597 [59]；Stephenson 等 E-MTAB-10026 [49] 中双臂均衡的英国 Cambridge（36 COVID vs 11 Healthy）与 Newcastle（39 vs 10；剔除单臂 Sanger）中心通过审核，得到 96 名 ADT+ 基线供者（214,362 个 PBMC，≤ 2,500 细胞/供者；~COVID + Site + Sex + Age_z，df = 91；92.7% 细胞已为 Hao 8 态参考覆盖且 12 态分辨率下含 0 个单臂 S_insuff 状态）。因事前锁定协议第 3 节以 CrossSite（基于作者标签训练的零 RNA 192-ADT 分类器，含 482 状态内 DE 与 92 纯组成基因）为主标签而第 5 节以 CanonicalGate（零作者标签纯抗体门控规则，含 547 状态内 DE 基因；两套一致率 68.55%）指定 ΔFAR@10% 主终点，正文并列透明报告两套真值（图 4A；附图 S5；表 2；附表 S46–S50）。"
                "OpenKit 在单线程纯 CPU 上耗时 32.6 秒完成全流程（拟合 7.5 秒 + 查询/OOD/归因 25.1 秒），快于 RTX 5090 GPU scAdam（52.3 秒，scParadise 1.2.0 [32]）、scANVI（142.4 秒，慢 4.4×）与 scPoli（1,715.4 秒，慢 52.6×；附图 S5D；附表 S46）。纯 192-ADT OOD 富集将未建模谱系排在前三位——Platelet_CD41*（42.4% 联合 / 23.4% 距离）、MAIT_Va72*（23.8%）与 HSPC_CD34*（23.2%），RBC_CD235ab* 为 13.4%——而已建模 B、DC、单核、NK、浆母及 CD4 T 谱系仅 1.1%–5.7%，已建模 CD8_T 为 13.7%（总联合 OOD 7.39%；附图 S5A；附表 S48）。在蛋白核验生物学决策审计中（附表 S49–S50），全部三分解方法在 92 个纯组成基因上实现 0/92（0.0%）零误报（对照全队列 PB 26/92 = 28.3% 误判 CD3E、S100A8/9/12、VCAN、CD14）；在扩张 1.92 倍的未建模血小板标志 TPM4 上，闭集 Harmony 与全队列 PB 均误报状态内（名义 BH FDR ≤ 0.05）而全部开放集方法干净弃权，同时 OpenKit、scANVI OpenOOD、scAdam 与 Harmony 均检出蛋白核验的 CD14_Mono 内部干扰素基因（IFI44L +2.37，p = 9.3 × 10⁻⁴；EPSTI1 +1.81，p = 3.0 × 10⁻⁶；scPoli 两者皆漏检）。"
            ),
            (
                None,
                "然而尤为关键的是，在这套参考覆盖度 > 92% 的自然血液队列上，无论按哪套真值定义，OpenKit 均既未确立优势也未确立 ±2.0 pp 实用等效，在强制前 10% 覆盖上排名第 9/10 位（附图 S5B–D；表 2；附表 S46–S47）。在纯抗体 CanonicalGate 下，OpenKit 的 FAR@10% 为 40.00%、名义 BH FDR ≤ 0.05 经验 FAR 为 48.36%，高于同模型 OpenKit 1-Bin（34.33% / 46.95%）、OpenKit Closed（35.00% / 46.52%）、Harmony（34.67% / 46.56%）、scANVI Closed（36.00% / 46.61%）、scANVI OpenOOD（38.67% / 48.09%，ΔFAR@10% = +1.33 pp [−4.55, +7.21]）、scAdam OpenOOD（38.00% / 49.30%，ΔAURC = +0.0080 [+0.0009, +0.0151]）、scAdam 1-Bin（32.67% / 48.44%，ΔFAR@10% = +7.33 pp [−3.33, +17.99]，ΔAURC = +0.0423 [+0.0045, +0.0801]）以及强制前 10% 下的全队列 PB（28.67%，+11.33 pp [−7.06, +29.72]），但在名义 BH FDR ≤ 0.05 下仍显著优于全队列 PB（57.01%）。"
                "在 CrossSite 下强制前 10% 排序一致（OpenKit 43.00% 对 scAdam 1-Bin 37.67%、OpenKit 1-Bin 38.67%、OpenKit Closed 39.33%、Harmony 39.33%、全队列 PB 40.00%、scANVI Closed 40.67%、scAdam OpenOOD 41.00%、scANVI OpenOOD 42.00%），仅在名义 BH FDR ≤ 0.05 下 OpenKit 于 CrossSite（51.45% 对 scANVI 52.29%、Harmony 54.43%、全队列 PB 68.94%）与 Author18State（52.79%）居最低。须明确指出，全部参考方法在名义 BH FDR ≤ 0.05 下经验 FAR 达 46%–54%，源于 RNA 至蛋白标签错分以及 1× IUT 统计边界与 1.5× / 0.15 评测真值裕度之间的 Mixed 区间差异。两套标签共同界定了清晰适用边界：当参考覆盖 > 92% 且无 S_insuff 状态时，多簇 OOD 会过度细分已建模状态，反而不如同模型 1-Bin 或闭集路由（见下文部署工作流）。"
            ),
            *_v25_sinsuff_paragraphs_zh(),
            (
                "人类椎间盘退变（IVDD）临床压力测试：内皮审计、复现边界与年龄混杂诊断",
                "与 COVID-19 外周血（Liu，46 供者）及多发性骨髓瘤（MARS-seq，66 供者）中的阳性临床归因演示相呼应，我们将 OpenKit 置于 9 队列人类椎间盘退变（IVDD）髓核（NP）单细胞图谱上开展严苛临床压力测试（374,508 细胞、54 供者：7 个手术 10x 3' scRNA 发现队列 253,686 细胞、27 供者，外部尸体队列 GSE230809 [59,943 细胞、11 供者] 与外部手术 scRNA 队列 GSE153066 [60,879 细胞、16 供者]；图 5A–E；附表 S28–S31、S35–S36）[39, 48, 60–64]。"
                "鉴于健康成人髓核呈生理性无血管特征、而手术突出标本可伴随肉芽组织/纤维环裂隙新生血管及 scRNA 与细胞核捕获差异，直接从原始 UMI 矩阵审计 PECAM1⁺ 检出率提供了明确生物学核查（图 5B 上；附表 S35）：尸体髓核 GSE230809 原始 PECAM1⁺ 检出极为稀疏（18/59,943 = 0.030%），远低于手术发现图谱（4.23%）与手术 GSE153066（5.23%）。未中心化闭集迁移与该原始信号严重背离，将 GSE230809 中 84.43%（健康 3d）与 89.46%（退变 8d；合并细胞占比 88.1%；图 5B 下）指派为内皮细胞；OpenKit 数据集标准化五头闭集集成单独将其压降至 8.23%（4,932/59,943），完整开放集球面门控进一步降至 1.15%（687/59,943，将 80.68% 全体查询联合 OOD 路由至 ≤ 4 个供者和谐化亚群，其身份尚待独立验证）。相反，在原始 PECAM1⁺ 达 5.23% 的手术 GSE153066 中，完整开放集仅判 0.43%（261/60,879；联合 OOD 23.29%）为内皮细胞，提示数据集内列 z-score 在剧烈组织组成偏移下可能产生 OOD 过度拒识。"
            ),
            (
                None,
                "严守预设外部复现协议（研究方法；图 5C；附表 S31），GSE230809 上两项主要相关性增益终点均为负值且跨 0 并远低于 +0.10 阈值（ΔR vs All-Cell = −0.0885 [−0.2058, +0.0953]；vs Conv. Log2 = −0.1367 [−0.2296, +0.0757]），两项敏感性切片亦低于 +0.10（剔除创伤队列 GSE165722：Sens. 1 点估计 +0.0149；剔除年龄失衡 GSE244889：Sens. 2 点估计 −0.0950；敏感性切片未计算自助法 CI），正式触发阴性复现边界报道。"
                "精确供者年龄分布（图 5D 左；附表 S36）暴露了与建模前剔除 GSE228597 类似的严重协变量正性违背：健康尸体对照（21–27 岁）与退变供者（37–68 岁）存在长达 10 年的零重叠断层。因此，定理 2 拟合 ~Deg + Age（守恒误差 6.99 × 10⁻¹⁵；图 5D 右）本质上依赖线性外推并凸显严重混杂失稳——名义 p_dom < 0.05 基因由 804 剧烈变动至 449（净降 −44.2%：159 保留、645 消失、+290 新晋名义；0 个全基因组 FDR ≤ 0.05）——证实 GSE230809 中退变效应无法与年龄可靠分离。在供者年龄部分重叠（32–40 岁 vs 38–47 岁）且具性别信息的手术 GSE153066 中，校正 ~Deg + Age + Sex（守恒误差 1.24 × 10⁻¹⁴）使名义候选由 19 增至 50（p_dom < 0.05）；排名前六的编码蛋白 HGNC 基因依次为 NAB1（+0.43，p_dom = 0.015）、AKIRIN1（+0.55，p_dom = 0.016）、DNAJB6（+0.73，p_dom = 0.019）、GSDMD（−0.54，p_dom = 0.019）、RRM2B（+0.37，p_dom = 0.020）与 AFF4（+0.55，p_dom = 0.020；图 5E），因 n = 16 下全部六个基因的全基因组 BH FDR = 1.00，均严格界定为探索性候选。"
            ),
            (
                "稀疏信号配对对照、跨情景总评、CPU 耗时拆分与诊断部署工作流",
                "在汇总跨情景均值前，我们审计了与 10x 3' 参考共享同一批 8 名志愿者（P1–P8）的跨化学 10x 5' 纵向配对疫苗 CITE-seq 队列（GSE164378 + 54-ADT，Day 0 vs Day 2，49,147 质控细胞，配对设计 ~Day2 + Donor；图 6A、附图 S3B；附表 S24–S25、S40）[23]。纯 54-ADT 门控证实接种后 CD14 单核细胞温和收缩（合并细胞占比 27.0% → 19.2% [附表 S25]；供者均值 27.5% → 20.4% [附图 S3B；附表 S40]），而 3,000 个表达基因中仅 85 个（2.8%）达真实状态内信号门槛。因此强制前 10%（300 基因）施加精确数学下界 (300 − 85)/300 = 71.7% FAR，16 种方法均聚于 86.0%–87.0%（AURC 0.893–0.896；图 6A；附图 S2）。而在名义 BH FDR ≤ 0.10 决策下——图 6A 以独立顶部状态栏与下方 0% 基线物理区隔——OpenKit、Harmony、scANVI OpenOOD 与 scPoli OpenOOD 均产生 0 次调用（经验 FAR N/A；配对守恒误差 1.85 × 10⁻¹⁵），而全队列伪体 PB 触发 44 次调用且经验 FAR 高达 63.6%。"
            ),
            (
                None,
                "汇总全部 9 个高信号基准与 16 种方法（表 3；图 6B；附图 S1A、S2；附表 S32–S34），OpenKit 取得全榜最低九情景平均 FAR@10%（12.48%，优于无参考 kNN Nbhd DE 12.66%、GPU scANVI OpenOOD 13.06%、scPoli Closed 14.59%、scPoli OpenOOD 15.79%、Simple 1-Bin 15.87%、Harmony 16.26%、CellTypist 16.68%、RefPCA-Uncal 20.55% 与全队列 PB 39.28%），并在全部 14 种参考锚定方法中包揽三项汇总指标第 1 名——平均 FAR@10%（12.48%）、平均 FAR@20%（21.18% 对 scANVI OpenOOD 22.46%）与平均 AURC（0.3952 对 scANVI OpenOOD 0.4016）；无参考 kNN Nbhd DE 凭借合成 BMMC 分数在平均 FAR@20%（20.80%）与 AURC（0.3920）点估计略领先，却在多批次临床血液退化（RA 36d 0.5920 对 OpenKit 0.5639；Liu 46d 0.2879 对 0.2788）。OpenKit 的跨情景均值优势源于避免缺失与跨平台崩溃而非单列通吃（单列 AURC 2/10 居首、单列 FAR@10% 0/10 严格居首；14 种参考法内部最坏单情景 FAR@10% 遗憾为 6.67 pp [scANVI OpenOOD 6.00 pp]，全 16 法口径为 14.08 pp [kNN 8.67 pp]）。"
            ),
            (
                None,
                "将一次性参考拟合与后拟合查询归因耗时清晰拆分（图 6C；表 4；附表 S41–S42）：一次性 4 折供者分组交叉验证参考校准在 10,000 个 Liu 细胞上耗时 9.36 秒、在 15,916 个 Hao PBMC 细胞上耗时 14.95 秒（1,200 HVGs）且可无限复用（E-MTAB-10026 中为 7.5 秒）；后拟合查询归因在纯 CPU 上呈严格线性 O(N) 扩展，从 5k 细胞 0.352 秒增至 80,000 细胞仅需 4.693 秒（0.59 秒/万细胞，β 守恒误差 ≤ 1.55 × 10⁻¹⁵）。图 6D 给出实用部署工作流（openkit_decompose_anndata）：分析师在参考覆盖 > 92% 且低 OOD 触发时可直接选择闭集路径（2A，enable_ood=False），而在存在谱系缺失或跨平台偏移时采用默认开放集球面门控与多簇亚群发现（2B，enable_ood=True），两条路径共同进入统一的双臂支持核查、定理 2 EB-IUT 引擎与三分解临床归因输出。"
            ),
        ],
    ),
    (
        "讨论（Discussion）",
        [
            (
                "实证组件消融：S_insuff 弃权、多簇 OOD 亚群细分与锚点重中心化的适用边界",
                "单线程锁定与五随机种子同模型 2×2 因子消融（图 1D–E；附表 S43–S45）及配对二分/三分对照（图 1B–C；附表 S1）在零跨模型混杂下剥离了 OpenKit 的三项实证机制。第一，显式隔离 S_insuff 直接切断单臂新发状态的不可辨识误差，使 7 种架构中的 5 种误归因率明显下降并令 OpenKit 腰斩（附表 S1：14.3% → 7.0%；单线程附表 S55：13.6% → 6.8%）。第二，在真实多谱系缺失下（BMMC Fold A），供者和谐化多簇 OOD 亚群是降误主导因素——在同一套五头模型内将 FAR@10% 由 Closed_NoOOD（30.1%）与单箱 Unknown（44.2%，两折均值 24.6%）压降至单线程锁定 0.5%（两折均值 0.31%；多线程 Fold A 1.5%、两折均值 0.9%），彻底证伪单箱 Unknown 启发式。第三，在跨测序平台（10x 3' → Seq-Well，图 1E；附表 S44）场景中，查询锚点重中心化有效缓解距离门控饱和（同模型内降 13 倍：23.1% → 1.8%，区别于相对 RefPCA-Uncal 的 44 倍总降幅）、将联合 OOD 由 27.3% 降至 12.2% 并改善单箱路由（7.5% → 4.9%，AURC 0.439 → 0.382）；但在 Seq-Well 多簇分支下，开启锚点在 5/5 种子令 FAR@10% 由 1.27 ± 0.28% 升至 2.87 ± 0.61%（略高于 Closed_NoOOD 2.53%），表明锚点重中心化控制距离饱和而最优路由取决于队列结构。"
            ),
            (
                "与深度变分迁移、无参考邻域、可弃权两分解基线及完备参考场景的客观定位",
                "16 方法总榜、完备参考对照（图 2E）、盲态 96 供者 192-ADT 外部验证（附图 S5）与四方法 S_insuff 验证（附图 S6）共同明确了各方法范式的清晰适用区间。当同平台参考完整覆盖查询状态时（BMMC Complete_Ref，图 2E），OpenKit（均值 7.5%，AURC 0.361）与 Harmony、scPoli 相当，而 SingleR（4.4%，0.351）与 GPU scANVI OpenOOD（5.4%，0.351）误差更低；在同平台 10x 3' GSE155673（图 4B）中，加载 OpenKit OOD 亚群与定理 2 后端的 GPU scANVI OpenOOD 点估计更低（8.3% vs 15.0%；13.0% vs 16.6%），却在跨平台 MARS-seq 骨髓瘤发生检出力崩塌（仅 1 次名义 FDR ≤ 0.05 调用对 OpenKit 613 次）且依赖 GPU 训练。在强状态内队列如 MARS-seq 66d（#10/16 完备、#9/13 缺失）与 Liu 46d（#10/16 AURC，图 4C 中 scANVI OpenOOD 略 Pareto 占优）上，闭集或单箱流程 AURC 同样有竞争力，但 OpenKit 在 MARS-seq 保持 0.00% FAR（613–834 调用）并在 Liu 46d 拦截 68.9% 全队列 PB 假阳性。在盲态 96 供者 192-ADT Stephenson 队列（92.7% 为 Hao 8 态覆盖且无单臂状态）上，OpenKit 以 32.6 秒纯 CPU 运行并拦截血小板 TPM4 泄漏，但在强制前 10% 覆盖排名第 9/10 且在 CanonicalGate 与 CrossSite 下均未确立优势或 ±2.0 pp 实用等效（scAdam 1-Bin 与 scAdam OpenOOD 在 CanonicalGate 下 ΔAURC 显著占优；附图 S5B–C）。相反，当队列存在真实双臂支持不对称时（附图 S6；附表 S51–S56），唯有完整 OpenKit 三分解能同时保住全组织精确守恒、消除主单臂区室的不可辨识误归因并在表 S56 已知注入 CD14_Mono 压力测试中与 2W_Shared2IUT 同步实现 0.00% 未注入 FDP——同时坦诚以注入检出率（32.07% 对 2W_Shared2IUT 47.67%）与极端单臂区室名义 FDR ≤ 0.05 召回换取严格零泄漏弃权。无参考 kNN 邻域 DE [16, 17] 九情景平均 FAR@20% 与 AURC 略占优，但在多批次临床血液退化（RA 36d #15/16；Liu 46d 0.2879 对 0.2788）且无法提供具名精确三分解恒等式。因此 OpenKit 的定位清晰而鲜明：在谱系缺失、跨平台偏移或双臂支持不对称场景下以纯 CPU 高速计算位列全部 14 种参考锚定方法三项均值指标第 1，而在 > 92% 高覆盖且无 S_insuff 的同平台队列上建议切换 enable_ood=False。"
            ),
            (
                "方法学局限、统计假设与临床适用边界",
                "六项统计与操作边界须明确说明。第一，本文基准主要对比参考锚定迁移方法与未分层全队列伪体下界，未涵盖从头聚类加分层负二项伪体 DE 流程（如 Harmony + Leiden + muscat/edgeR/limma-voom）；OpenKit 定位为确保精确加和守恒的细胞平均线性 CP10K 会计层，而非取代计数级分层 DE 流程。第二，在线性细胞平均 CP10K 尺度（e_d(g) = Σ_k π_{d,k} μ_{d,k}(g)）实现精确守恒伴随三项结构特性：（a）不同文库大小细胞（如血小板与浆母细胞）获同等权重且受极高免疫球蛋白/血红蛋白表达的细胞内文库闭合影响；（b）跨 S_shared 求和可能抵消相反方向谱系调控并稀释稀有状态，且比例加权锚点 μ_pool 会将交互项 (Δπ)(Δμ) 分流至 β̂_shift；（c）无权重同方差供者 OLS 忽略供者细胞数差异及不均衡设计（如 75:21）下的异方差。第三，O(1) 绝对双臂支持阈值（≥ 10 细胞且 ≥ 2 供者各 ≥ 2 细胞）在大对照样本（n_ctrl ≥ 20）下易受约 0.019% 微量 RNA 串漏击穿（附表 S53 五种 RNA 架构均 N_Sinsuff_Triggered = 0），且当前假设双组对比不含逐批次支持校验；比例自适应或后验过滤支持规则是明确改进方向。第四，数据集内列 z-score（_zscore_cols）与 k_ood ≤ 4 上限在组织组成剧变时可引起过度拒识或压缩，如尸体脊柱 GSE230809（80.68% 联合 OOD 压入 ≤ 4 簇、阴性 ΔR = −0.0885/−0.1367 及违背正性的 10 年年龄断层）与手术 GSE153066（0.43% 内皮指派对 5.23% 原始 PECAM1⁺，n = 16 下 0 个 FDR ≤ 0.05 基因）。第五，删组刀切法（三项回顾队列严格对称重跑、E-MTAB-10026 与 LOO-12/13 中 GPU 固定上游预测）显示单队列 95% CI 普遍跨越 0 及 ±2 pp 等效带（图 4A；表 2），强调需综合多队列一致性、同模型消融与具体生物学决策审计。最后，小队列（n = 11–16）适于探索筛选，大队列（n = 36–96）支持 FDR 发现，稀疏信号对照（GSE164378，85 TP）应依名义 FDR ≤ 0.10 弃权（0 调用，FAR N/A）。将 OpenKit 拓展至加权/Huber 稳健回归、比例自适应 S_insuff、自适应 k_ood 及与计数 GLM 流程直连是未来重要方向。"
            ),
        ],
    ),
    (
        "结论（Conclusions）",
        [
            (
                None,
                "OpenKit（openkit-sc）为多供者单细胞差异表达提供了高速、纯 CPU 的开放集归因框架与形式化可识别性边界——在显式隔离单臂缺支持状态贡献（S_insuff）的同时，将细胞组成偏移与协变量校正后的状态内转录调控精准分离。"
                "通过整合显式 S_insuff 弃权、组盲供者和谐化多簇 OOD 亚群细分、数据集内列标准化球面 OOD 门控与锚点重中心化、协变量校正精确三分解守恒恒等式（定理 1–2）以及 Smyth EB 1× IUT 主导检验——并透明界定召回权衡、强基线对比、重抽样方差与高覆盖运行边界——OpenKit 为不完美图谱与跨平台单细胞队列提供了与分层伪体 DE 互补的可复现会计框架。"
            ),
        ],
    ),
    (
        "研究方法（Methods）",
        [
            (
                "队列整理、参考状态分类体系、供者外折划分与全转录组 CP10K 归一化",
                "全部 17 个公开人类单细胞数据集构成的 9 套基准体系 / 10 套测序队列（1,279,832 质控细胞、扣除 GSE164378 3'/5' 重叠志愿者 P1–P8 后 340 名去重供者；表 1；明确区分 Public_Raw_Input 与 Processed_Analysis_Object 的 40 行输入 SHA256 清单见附表 S45）均保留原始整数 UMI 矩阵：（1）Hao PBMC 3' 参考（161,764 细胞、8 供者；Day 0 健康参考在 8 个白细胞谱系 B_Cell、CD14_Mono、CD16_Mono、CD4_T、CD8_T、DC_pDC、NK、Plasmablast 内每态下采样 ≤ 2,500 细胞，附表 S42 实拟合 15,916 细胞）[23]；（2）Luecken BMMC 134-ADT（GSE194122；90,261 细胞、9 供者、4 中心、7 主要谱系 B_Lineage、CD4_T、CD8_T、Erythroid、HSPC、Myeloid_Mono_DC、NK；零泄露跨中心外折：Fold A 以 site1–2 训练测 D6–D9，Fold B 以 site3–4 训练测 D2–D5，剔除跨中心 donor1；30 组合 = 2 折 × 3 参考情景 × 5 场景）[58]；（3）COVID-19 39-ADT（GSE155673；56,482 细胞、12 供者）[37]；（4）Wilk Seq-Well（GSE150728；44,721 细胞、13 供者）[36]；（5）MARS-seq 骨髓瘤（GSE117156；54,753 细胞、66 供者；预锁定回顾外部）[38]；（6）Liu 10x 5' COVID-19（GSE161918；125,117 细胞、46 供者，~COVID+Age+Sex；预锁定回顾外部）[47]；（7）多批次 RA 自免外周血（Binvignat 等 [57]，CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b；108,717 10x 3' v3 细胞、36 供者 [18 RA vs 18 对照]，~RA+Sex+Stage+Batch；预锁定回顾外部）；（8）Hao 10x 5' 54-ADT 纵向配对疫苗队列（GSE164378；49,147 细胞、同一 8 志愿者 × Day 0/2，~Day2+Donor；去重计入）[23]；（9）Stephenson 10x 5' 192-ADT COVID-19 PBMC（E-MTAB-10026；纳入均衡中心 Cambridge [36v11] 与 Newcastle [39v10] 96 名 ADT+ 基线供者，≤ 2,500 细胞/供者得 214,362 细胞，~COVID+Site+Sex+Age_z；时间戳锁定盲态验证，协议 SHA256 = ffca4b46...；候选 GSE228597 [59] 因 100% 病例–批次共线性建模前排除）[49]；及（10）9 队列人类 IVDD 髓核图谱（374,508 细胞、54 供者、8 椎间盘细胞态：7 手术 10x 3' scRNA 发现队列 [GSE165722、GSE251686、GSE199866、GSE205535、GSE255768、GSE160756、GSE244889；253,686 细胞、27 供者]、尸体 GSE230809 [59,943 细胞、11 供者，10x 3' NP 解离] 与手术 scRNA GSE153066 [60,879 细胞、16 供者]）[39, 48, 60–64]。"
                "全转录组 CP10K 在筛选前 3,000 共享表达基因前基于全基因组总 UMI 计算：L_i = Σ_{all g'} C_{i,g'}，X_{i,g}^CP10K = 10⁴ · C_{i,g} / max(L_i, 1)，X_{i,g}^log = ln(1 + X_{i,g}^CP10K)（参考对数变换基准建议用于迁移稳定性 [65]，而供者守恒分解在线性 X_{i,g}^CP10K 上进行）。"
            ),
            (
                "正交零 RNA 表面蛋白（ADT）参考真值定义",
                "为降低 RNA 标志基因循环性，四项 CITE-seq 基准在推理阶段严格零 RNA 输入地基于表面蛋白（ADT）预测或门控细胞真值（明确区分确定性纯抗体门控规则与以多模态作者标签训练的 ADT 分类器）：（1）BMMC GSE194122（134-ADT）在每一外折训练集标准化 CLR 蛋白特征（截断 [−8, 8]）并针对精选多模态 7 谱系标注拟合 L2 逻辑分类器（C = 0.5），全部 16 种评测方法仅见 RNA 计数；（2）GSE155673 纯 39-ADT 严格依 CLR 表面抗体实施 8 白细胞确定性门控（评测缺乏 CD41/CD235a 的 Natural8Ref 与省略单核/B/浆母细胞的 Omit Mono+B+Plasmablast，并经 MarkerExcluded 剔除 158 个经典谱系、线粒体、核糖体、HLA 与免疫球蛋白基因）；（3）GSE164378 纯 54-ADT 纵向 Day 0 vs Day 2 完全依据 54 抗体面板门控；（4）盲态 E-MTAB-10026 纯 192-ADT 对 188 种非同型 TotalSeq-C 抗体执行细胞级 CLR 归一并扣减供者匹配同型对照，并列构建两套 12 态定义以化解协议第 3 节与第 5 节分歧（一致率 68.55%）：Pure192ADT_CanonicalGate_12State（100% 纯抗体确定性门控、零作者标签、零 RNA，协议§5；天然 S_insuff 验证增设 AB_CD14 > 0.45 & AB_SIGLEC1 > 1.0 CD14_Mono_CD169hi）与 Pure192ADT_CrossSite_12State（仅输入 192-ADT 蛋白但以作者聚类训练的跨中心 L2 逻辑分类器，协议§3；补充说明 S5–S6；附表 S46–S54）。"
            ),
            (
                "五头供者外校准集成、锚点重中心化球面 OOD 门控与 RefPCA-Uncal 消融（transfer.py）",
                "与冻结核心代码 openkit_sc/transfer.py:87–364 完全一致（表 5）：OpenKitTransferModel 按参考 X^log 方差选取 H = 1,200 共享 HVGs 并拟合五种组盲迁移头（零疾病标签）。_zscore_cols(X) 在各自数据集内部按基因列跨细胞 z-score 标准化（axis = 0，截断 [−8, 8]），_row_l2_normalize(X) 按单细胞行执行 L2 单位球面归一（axis = 1）：G1（cosine_uncentered）未中心化行 L2 归一类质心；G2（cosine_zscored）数据集内列 z-score 后行 L2 归一类质心；G3（logreg_selfz_sph）列 z-score 球面 PCA（≤ 40 PCs）上 L2 逻辑回归（C = 2.0）；G4（mlp_selfz_sph）同一球面 PCA 特征上双层 MLP（(64, 32), alpha = 10⁻², 早停）；G5（logreg_ref_pca）参考标准化 PCA 逻辑回归（C = 0.5；G3–G5 均以 ≤ 15,000 均衡参考细胞训练）。参考供者分为 min(n_ref_donors, 4) 折拟合 NLL 校准温度 T_g 并收集供者外球面余弦距离 d_cos(i) = 0.5(1 − max_k cos(z_self_unit(i), C_pca_unit[k])) + 0.5(1 − max_k cos(x_self_unit(i), C_2[k]))，得 m_ref、MAD_ref、汇总 98 百分位 q_ref 与尾部倍率 z_ref = max((q_ref − m_ref)/MAD_ref, 2.0)。查询预测时按一致度自适应融合权重 w_ref = clip((a − 0.55)/0.30, 0, 1) × 0.20；当开启 enable_anchor_recenter 且高置信锚点 A = {max p_ens ≥ 0.70} 满足 |A| ≥ 200 时，τ_query = max(q_ref, m_anc + z_ref · MAD_anc)，满足 d_cos(i) > τ_query 或 max p_ens < 0.55 进入全体查询联合 OOD（补充说明 S2）。作为对照消融基线，RefPCA-Uncal 采用固定参考均值/标准差标准化查询 HVG，在参考 PCA 空间计算未重中心化的欧氏距离阈值，并以未校准自助法启发式 z 得分（附图 S1C 中 Score > 2.0）判定状态内主导性。"
            ),
            (
                "组盲供者和谐化 OOD 亚群细分（pipeline.py）",
                "与冻结核心代码 openkit_sc/pipeline.py 完全一致（表 5）：OpenKit 零细胞删除且全程屏蔽疾病标签。当 N_ood ≥ 100 时，在 OOD 细胞内选取前 min(800, G) 高离散基因并标准化，执行 TruncatedSVD（n_pc = min(15, N_ood − 1, n_hvg − 1)），若含 ≥ 2 名供者则执行仅针对供者 ID 的 Harmony（max_iter_harmony = 8）[22]，再经固定种子 MiniBatchKMeans（n_init = 5, batch_size = 2,048）划分为 nc = min(4, max(1, N_ood // 200)) 个亚群，形成 K_open = K_ref + nc 个互斥状态；N_ood < 100 时 K_open = K_ref。"
            ),
            (
                "定理 1 与定理 2：供者级精确三分解恒等式与协变量校正守恒（inference.py）",
                "与冻结核心代码 openkit_sc/inference.py 完全一致（表 5）：设 d ∈ {1, ..., D} 索引供者，条件 c_d ∈ {0, 1}，状态比例 π_{d,k}，细胞平均全转录组 CP10K 表达 e_d(g) = Σ_k π_{d,k} μ_{d,k}(g)。状态 k 进入 S_shared 当且仅当双臂总细胞权重均 ≥ 10.0、组平均比例 ≥ min_group_prop 且每臂至少 min(2, n_arm) 名供者各贡献 ≥ 2.0 细胞；其余进入 S_insuff。定义组盲汇总锚点 q_pool[k] = mean_d(π_{d,k})、μ_pool[k,g] = mean_d(π_{d,k} μ_{d,k}(g)) / max(q_pool[k], 10⁻¹²)、基线 E_0(g) = Σ_{k ∈ S_shared} q_pool[k] μ_pool[k,g] 与缩放分母 s_pool(g) = mean_d(e_d(g)) + 0.1，定理 1 构造 Y_d^tot(g) = (e_d(g) − E_0(g)) / s_pool(g)、Y_d^shift(g) = [Σ_{k ∈ S_shared} (π_{d,k} − q_pool[k]) μ_pool[k,g]] / s_pool(g)、Y_d^within(g) = [Σ_{k ∈ S_shared} π_{d,k} (μ_{d,k}(g) − μ_pool[k,g])] / s_pool(g) 与 Y_d^unident(g) = [Σ_{k ∈ S_insuff} π_{d,k} μ_{d,k}(g)] / s_pool(g)，满足逐点恒等式 Y_d^tot(g) ≡ Y_d^shift(g) + Y_d^within(g) + Y_d^unident(g)。定理 2：对任意满秩供者设计矩阵 X ∈ ℝ^{D × p}，施加共用伪逆 OLS 投影 P_X = (X^T X)^+ X^T 即保证精确线性守恒 β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff)（实测 IEEE-754 最大误差 ≤ 1.24 × 10⁻¹⁴；附图 S1B）。在线性细胞平均 CP10K 尺度分解是精确加和守恒的数学前提；有限样本供者方差经 Smyth 经验贝叶斯收缩稳定。"
            ),
            (
                "经验贝叶斯调节 t、Berger 1× IUT 主导性检验、匹配两分解基线与评测指标",
                "与 inference.py:482–523 一致：在活跃基因（mean_d e_d(g) > 0.05）上对各分量残差方差 s_m²(g)（df = D − p）执行 Smyth 经验贝叶斯收缩 [54] 得 df_tot = d_0 + df。为检验严格 1× 主导 |β_within(g)| > max(|β_shift(g)|, |β_unident(g)|)，在配对供者线性对比 Y_d^within ± Y_d^shift（若 S_insuff 非空并含 Y_d^within ± Y_d^unident）上实施 Smyth EB 调节 t 检验，计算正负半空间交并 p 值 p_w,pos(g)、p_w,neg(g) 及 p_dom,within(g) = clip(2 · min(p_w,pos(g), p_w,neg(g)), 0, 1)，直接送入 Benjamini–Hochberg FDR 校正 [66]。独立 S_insuff 验证（附表 S51–S55）在相同 W、X 与 EB-IUT 下构造三类匹配两分解基线：2W_Forced 将全部状态强制并入 S_shared；2W_DropReNorm 移除 S_insuff 细胞并在 S_shared 上重归一化比例；2W_Shared2IUT 保留未重归一化的 S_shared 比例但从 Berger IUT 中移除 Y_d^unident（导致 S_insuff 非空时全组织不守恒）。评测参考真值标注器（inference.py:730–745）在同一线性 CP10K 估计量上采用独立 1.5× / 1.25× 裕度（mag_thresh = 0.15）。并列安全风险–覆盖（inference.py:805–878；选择性分类 AURC [67]）按置信度稳定 mergesort 降序，相同得分块取精确块均值 FAR，在 10% 与 20% 覆盖报告 FAR@10% 与 FAR@20%，并在 5%–100% 40 网格上梯形积分 AURC。PureWithin_Rec20 与 PureWithin_WTop20 严格在真实状态内基因分母上计算联合前 20% 与纯状态内排序前 20% 召回率，而 Indep_WTop20 采用不依赖 OpenKit 三分解公式的独立分层逐态供者 OLS 真值。"
            ),
            (
                "已知注入半合成误归因压力测试与脊柱 IVDD 预锁定复现协议",
                "在 20 次重复已知注入压力测试（附表 S56）中，每次重复沿用真实 96 供者 E-MTAB-10026 协变量矩阵（~COVID + Site + Sex + Age_z）及实测 12 态供者比例（含真实组成偏移与病例单臂 Plasmablast 或 CD14_Mono），在 3,000 个基因上生成具真实谱系特异性的对数正态供者基线表达，保持 80%（2,400 个基因）严格未注入（δ_within ≡ 0），对其余 20%（600 个基因）施加 1.45× 乘性状态内注入；经验未注入 FDP 定义为名义 BH FDR ≤ 0.05 检出中未注入基因占比 N_called(non-injected) / max(N_called(all), 1)（零调用记为 0.00% FDP 与 0.0 次/轮）。在脊柱 IVDD 临床压力测试（图 5；附表 S31）中，基于三套手术发现队列（GSE165722、GSE251686、GSE244889）预锁定的共识模型（SHA256 = 28273433...）在外部尸体 GSE230809（n = 11）上以 ΔR（OpenKit 状态内估计相对全细胞未分层伪体 All-Cell 或常规对数伪体 Conv. Log2 的发现–外部效应相关系数 Pearson r 增益）评估，预设通过阈值为 ΔR ≥ +0.10 且同步供者自助法 95% CI > 0，并附剔除创伤队列 GSE165722（Sens. 1）及年龄失衡 GSE244889（Sens. 2）两项敏感性切片。"
            ),
            (
                "对比套件、重抽样对称性、单线程复现范围与开放归档",
                "全部 16 种总榜方法及盲态 E-MTAB-10026 评测的 scAdam（scParadise 1.2.0 [32]，兼评原生 1-Bin 与 OpenOOD 两版）共享一致的全转录组 CP10K 输入、3,000 基因、协变量设计与（参考锚定方法）定理 2 EB-IUT 后端（Python/SciPy [68]）；GPU scPoli [29, 31]、scANVI [30, 69] 与 scAdam [32] 运行于单张 NVIDIA RTX 5090，配合全队列伪体 PB [5, 54] 与无参考 kNN 邻域 DE [17]（24 个供者和谐化软邻域）。为避免多线程 BLAS 浮点归约扰动 max p_ens = 0.55 边界附近约 0.01% 细胞，同模型 2×2 消融（附表 S43–S44）、盲态 E-MTAB-10026 验证（附表 S46–S50）、已知注入压力测试（附表 S56）与 /tmp 核验脚本均锁定单线程 BLAS（1/1/1/1），并在随包真实骨髓 Fold A 样本验证数组级逐比特一致（max|diff| = 0.0）、在锁定 Wilk seed=42 验证 FAR@10% 逐比特一致（历史 16 方法全套基准未在单线程重跑）；40 行运行版本与 10 队列输入 SHA256 清单归档于附表 S45。"
            ),
            (
                None,
                "凡名义 BH FDR ≤ 0.05/0.10 下 N_Called = 0（如 GSE164378），经验 FAR 一律报告为 N/A。配对不确定度采用留一供者（n = 12–13）或分层删组刀切法（22×3d MARS-seq、23×2d Liu、18×2d RA 及 E-MTAB-10026 21 中心×状态块）[70]：三项回顾外部队列中 OpenKit、Harmony 与 CellTypist（majority_voting=True）均每块从零重跑；Wilk/GSE155673 LOO-12/13 与 E-MTAB-10026 中 OpenKit、1-Bin、Closed、Harmony 与 CellTypist 每块重跑迁移聚类，而逐细胞 Scanpy/SingleR（LOO-12/13）与 GPU scANVI、scPoli、scAdam 切片复用全队列上游预测、每块重算定理 2（表 2 明确标注）。独立 S_insuff 验证（附表 S51–S55）在 100% 冻结对称细胞标签与 t_dom 后端下执行，零阳性分母严格标为 N/E。冻结版 openkit-sc（核心 SHA256 = d385d5b1df282b83b26962da74f58fdd499e0098d7efb4a0c49cdef228044c29）、56 张附表、预锁定验证协议、E-MTAB-10026/Wilk/BMMC 充分统计量 fixture、独立验证与已知注入脚本、声明溯源矩阵及 8 项单线程 /tmp 核验套件均归档于 openkit-sc 发布包（https://github.com/babarose2023/openkit-sc；https://doi.org/10.5281/zenodo.24688734）。"
            ),
        ],
    ),
    (
        "补充材料（Additional files）",
        [
            (
                None,
                "Additional file 1（Additional_file_1_Supplementary_Information.pdf）：补充说明 S1–S7（定理 1–2 证明、五头集成与 5 种子消融、正交 ADT 门控、脊柱 IVDD 预锁定复现边界、盲态 E-MTAB-10026 协议分歧披露、S_insuff 四方法与已知注入压力测试说明及附表 S1–S56 导引）与附图 S1–S6。"
            ),
            (
                None,
                "Additional file 2（Additional_file_2_Supplementary_Tables_S1_to_S56.xlsx）：零截断完整 Excel 工作簿，含 README_Index 与全部 56 张经审计数据表（附表 S1–S56，涵盖 10 队列输入哈希附表 S45、盲态 E-MTAB-10026 审计附表 S46–S50、独立四方法 S_insuff 验证附表 S51–S55 及 20 次重复已知注入压力测试附表 S56）。"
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
                "全部 17 个公开人类单细胞数据集构成的 9 套基准体系（10 套测序队列）均可通过 GEO、ArrayExpress/BioStudies 与 CZ CELLxGENE 获取（GSE164378 [P1–P8 志愿者 10x 3' 与 10x 5']、GSE194122、GSE155673、GSE150728、GSE117156、GSE161918、CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b [Binvignat 等 RA 外周血]、E-MTAB-10026，以及 9 套人类 IVDD 队列 GSE165722、GSE251686、GSE199866、GSE205535、GSE255768、GSE160756、GSE244889、GSE230809、GSE153066；输入哈希见附表 S45）。冻结版 openkit-sc 源码（MIT 许可）、CLI 工具、全部 56 张附表（Additional file 2）、真实 BMMC Fold A 样本、E-MTAB-10026/Wilk/BMMC 充分统计量 fixture、预锁定验证协议、已知注入压力测试脚本、声明溯源矩阵及 8 项隔离 /tmp 复现入口（bash reproduce_final_independent_verify.sh；独立重算命令 python scripts/reproduce_sinsuff_external_validation.py --bundle-dir .）已公开归档于 openkit-sc 发布包（v2.0.0；GitHub 代码仓库：https://github.com/babarose2023/openkit-sc；永久 Zenodo 归档：https://doi.org/10.5281/zenodo.24688734）。"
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
                "衷心感谢复旦大学附属华山医院骨科与深圳大学医学部在研究平台与计算资源方面给予的支持，并感谢公开发布上述全部人类单细胞与 CITE-seq 参考及临床数据集的各研究团队与联盟。"
            ),
        ],
    ),
]

FIGURE_LEGENDS_ZH = [
    (
        "图 1. OpenKit 核心架构、S_insuff 概念机理、实证三分解增益与锁定同模型 2×2 消融。",
        "（A）四阶段 openkit-sc 流程（精确阈值见表 5）：（1）健康参考图谱（K_ref，1,200 HVGs）与多供者查询队列（全转录组 CP10K，设计矩阵 X = [1, cond, Z]）；（2）五头球面 OOD 门控（G1–G5，汇总 q_ref 锚点重中心化，d_cos > τ_query 或 max p_ens < 0.55）；（3）组盲供者 Harmony OOD 多簇细分（N_ood ≥ 100、≤ 15 PCs、k_ood ≤ 4，零细胞丢弃）与双臂供者支持划分（S_shared：双臂总权重 ≥ 10、比例 ≥ min_group_prop 且每臂 ≥ min(2, n_arm) 供者各 ≥ 2 细胞 vs S_insuff）；（4）精确守恒三分解（≤ 1.24 × 10⁻¹⁴）与 Smyth EB 1× IUT，隔离 β̂_unident（S_insuff）并干净弃权。"
        "（B）病例独现新发状态（S3*，+2.0）对 S3* 独占标志基因（μ_S1 = μ_S2 = 0）的概念示意：强行二分法泄漏不可辨识信号（示例 +1.0 / +1.0），而 OpenKit 将其隔离于 β̂_unident。"
        "（C）BMMC CaseOnly_EmergentState 上配对二分（红）与三分（深蓝）20% 覆盖不可辨识误归因（5/7 架构下降，闭集 SingleR 与 Hard LogReg 几乎不变；附表 S1；单线程四方法审计见附表 S55）。"
        "（D）单线程锁定 BMMC 16 缺失同模型消融（四项 2×2 组合加 Closed_NoOOD；附表 S43）。"
        "（E）五种子 Wilk Seq-Well 锚点重中心化轨迹（附表 S44）：上，距离 OOD（23.1% → 1.8%）与联合 OOD（27.3% → 12.2%）；下，单箱 FAR@10%（7.5% → 4.9%，↓）对比多簇 FAR@10%（1.3% → 2.9%，5/5 种子 ↑；虚线 Closed_NoOOD = 2.5%）。"
    ),
    (
        "图 2. 人类骨髓（BMMC GSE194122）按外折分层受控缺失、开放集路由与完备参考对照。",
        "（A）未见供者 Fold A（D6–D9；n = 4,515）同时省略 Myeloid* 与 B* 时的 UMAP（134-ADT CLR 真值；空心圆标示 OpenKit OOD）。"
        "（B）Fold A 行归一化混淆矩阵（%）及细胞数（n = 236–1,576）：缺失 B*（79%）与 Myeloid*（67%，28% 溢出至 HSPC）路由至 OOD 亚群，已建模红系、HSPC 与 NK 保持 85%–93% 对角纯度，RNA 难以区分的初始 CD4/CD8 T（42%–43%）路由至 OOD_2。"
        "（C）10 种参考锚定方法在 BMMC 16 缺失情景按外折分层的 FAR@10%（实心圆 Fold A，空心菱形 Fold B；† RTX 5090 GPU 对照；附表 S4–S5）。"
        "（D）16 缺失情景按外折分层的 10%–50% 风险–覆盖曲线（实线 Fold A 中 OpenKit 最低；虚线 Fold B 中 Harmony 与 scANVI OpenOOD 略更低）。"
        "（E）与图 C 同标尺同排序的完备参考描述性对照（10 组合、零缺失；SingleR 4.4% 与 scANVI OpenOOD 5.4% 低于 OpenKit 7.5%）。"
    ),
    (
        "图 3. 跨平台 OOD 门控对比、五组转移审计、谱系特异性与分栏配对刀切法森林图。",
        "（A）Wilk Seq-Well PBMC 由 10x 3' 迁移的 2×2 共用坐标 UMAP（列：未校准 RefPCA-Uncal vs OpenKit；行：距离门控 vs 联合 OOD；分层 18,344 细胞展示保留 100% 稀有未建模细胞，标题标全队列 44,721 细胞精确比例；OpenKit 联合格区分距离门控已建模 [深蓝，n = 149]、仅置信度已建模 [天蓝，n = 1,191] 与未建模谱系 [橙]）。"
        "（B）五组跨平台迁移双指标审计，并列展示距离门控（实心）与全体查询联合 OOD（空心；*外部队列；Vacc. 5' RefPCA 联合 N/A；附表 S6）。"
        "（C）Wilk 各谱系 OpenKit OOD 富集，四个未建模谱系严格居前四位（附表 S7）。"
        "（D）Wilk（n = 13）与 GSE155673（n = 12）按 10%（左，深蓝）与 20%（右，橙）分栏排布的留一供者 ΔFAR 森林图，开口箭头（←/→）标示截断范围并内联无约束正态近似精确区间（完整见表 2）。"
    ),
    (
        "图 4. 外部刀切法审计、正交零 RNA 39-ADT 基准与 Liu 46 供者 COVID-19 归因。",
        "（A）跨三大预锁定回顾外部队列（MARS-seq 66d、Liu 46d、RA 36d，每块对称重跑）、纯 39-ADT 缺失及盲态 96 供者 192-ADT 外部队列（E-MTAB-10026，21 中心×状态块；并列 CanonicalGate 与 CrossSite；†GPU 上游预测固定、每块重算定理 2；附表 S37–S39、S47）的配对 ΔAURC 95% CI 森林图：回顾性区间跨 0，而 E-MTAB CanonicalGate 对 scAdam 1-Bin（+0.0423 [+0.0045, +0.0801]，红）严格大于 0（完整 192-ADT 与 S_insuff 见附图 S5–S6）。"
        "（B）正交 GSE155673 纯 39-ADT 零 RNA MarkerExcluded 基准，并列展示多谱系缺失（彩色柱：scANVI OpenOOD 13.0%、OpenKit 16.6%）与缺 CD41/CD235a 的粗粒度 8 门控真值（灰柱）。"
        "（C）Liu 46d（~COVID + age + sex）名义 BH FDR ≤ 0.05 经验 FAR 对召回前沿，标示全部 12 种方法（scANVI OpenOOD 略 Pareto 占优于 OpenKit）。"
        "（D）Liu 46d 参考归因象限图：确认 785 个状态内 DE 基因（深蓝），拦截 226/328 全队列伪体假阳性（橙）并正确排除 8/8 纯组成偏移基因（红菱形）。"
    ),
    (
        "图 5. 人类椎间盘退变（IVDD）九队列图谱（374,508 细胞、54 供者）临床压力测试。",
        "（A）七队列手术发现髓核图谱 UMAP（253,686 质控细胞，8 状态）。"
        "（B）两段式原始 UMI 内皮审计（附表 S35）：上，各队列质控细胞原始 PECAM1⁺ 精确检出率与 n/N 分母，对比稀疏尸体 GSE230809（0.03%）与手术发现（4.23%）及手术 GSE153066（5.23%）；下，合并细胞级内皮指派对比未中心化闭集（GSE230809 合并 88.1%；分臂 84.4%/89.5%）、OpenKit 数据集标准化闭集（8.2%）与完整开放集（GSE230809 1.15%，GSE153066 0.43%）。"
        "（C）GSE230809 预锁定 SHA256 外部复现边界（两项主终点 95% CI 均跨 0 低于 +0.10；Sens. 1–2 仅点估计；附表 S31）。"
        "（D）精确供者年龄分布显示 GSE230809 存在 10 年零重叠断层（左；附表 S36）与 ~Deg + Age 定理 2 混杂失稳（右：804 → 449 名义 p_dom < 0.05 基因；0 FDR ≤ 0.05）。"
        "（E）GSE153066 前六位编码蛋白 HGNC 探索性基因的 ~Deg + Age + Sex 定理 2 分解（无量纲 s_pool 缩放 β̂；名义 p_dom = 0.015–0.020；全基因组 BH FDR 均为 1.00）。"
    ),
    (
        "图 6. 稀疏信号配对对照、九情景帕累托前沿、CPU 耗时拆分与部署工作流。",
        "（A）跨化学纵向配对疫苗对照（GSE164378 5' 54-ADT，同一 8 名 Hao 志愿者 P1–P8，N_TruePos = 85/3,000）：顶部状态栏将名义 BH FDR ≤ 0.10 零调用方法（0 调用、经验 FAR N/A；守恒误差 1.85 × 10⁻¹⁵）区隔于下方 0% 基线；青色虚线标示强制前 10% 数学下界 71.7%，而全队列 PB 触发 44 次调用且 FAR 高达 63.6%（附表 S24）。"
        "（B）15 方法九情景平均 FAR@10% 与平均 AURC 帕累托前沿（全队列 PB 超界于 39.3% / 0.563；表 3；附图 S1A、S2）。"
        "（C）后拟合查询线性 O(N) 纯 CPU 扩展性（5k–80k 细胞 4.69 秒，0.59 秒/万细胞），插框标示一次性参考拟合耗时（10k Liu：9.36 s；15.9k Hao：14.95 s；表 4；附表 S41–S42）。"
        "（D）实用部署工作流（openkit_decompose_anndata）：分析师在 > 92% 高覆盖参考上选择闭集路由（2A，enable_ood=False），或在谱系缺失/跨平台偏移下采用默认开放集球面门控与多簇亚群发现（2B，enable_ood=True），随后汇入统一三分解引擎（≤ 1.24 × 10⁻¹⁴）与三类归因输出。"
    ),
]
