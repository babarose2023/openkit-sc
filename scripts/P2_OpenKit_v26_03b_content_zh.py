#!/usr/bin/env python3
"""
P2_OpenKit_v26_03b_content_zh.py
Complete, fluent academic Chinese full-text translation mirrored 1:1 to the
upgraded *Genome Biology* Method English manuscript (Table 1->5, Fig 1->6, Refs 1->70, S1->S58).
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

_V17 = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/results/v17_sprint_audit")


def _v25_sinsuff_paragraphs_zh() -> list[tuple[str | None, str]]:
    """Dynamically builds TSV-verified Chinese S_insuff validation + v2.1.0 min_group_prop rescue paragraphs."""
    dm = pd.read_csv(_V17 / "V26_Sinsuff_4Method_IndependentValidation.tsv", sep="\t")
    dma = dm[dm["GeneSet"] == "AllExpressed"].set_index(["Scenario", "Method"])
    dj = pd.read_csv(_V17 / "V26_Sinsuff_4Method_SymmetricJK_CIs.tsv", sep="\t").set_index(["Scenario", "Comparator"])
    ds = pd.read_csv(_V17 / "V26_Sinsuff_SentinelGenes_Audit.tsv", sep="\t")
    db = pd.read_csv(_V17 / "V26_BMMC_CaseOnlyEmergent_4Method_Audit.tsv", sep="\t").groupby(["Label_Source", "Method"])[
        ["Unident_FC_Cov20", "FAR10", "AURC", "PureWithin_Rec20", "PureWithin_WTop20", "Indep_WTop20"]
    ].mean()
    d57 = pd.read_csv(_V17 / "V28_TableS57_MinGroupProp_RNATransfer_SinsuffRescue.tsv", sep="\t")

    def pct(sc, m, col):
        return f"{float(dma.loc[(sc, m), col]) * 100:.1f}%"

    def jci(sc, comp, c_pt, c_lo, c_hi):
        r = dj.loc[(sc, comp)]
        return f"{float(r[c_pt]):+.1f} pp [{float(r[c_lo]):+.1f}, {float(r[c_hi]):+.1f}]"

    def s57_val(sc, gset, arch, mgp, col):
        row = d57[(d57["Scenario"] == sc) & (d57["GeneSet"] == gset) & (d57["RNA_Architecture"] == arch) & (d57["min_group_prop"] == mgp)].iloc[0]
        return float(row[col])

    s_isg = ds[ds["Scenario"] == "EMTAB_Pure192ADT_CD169hi"]
    isg_2w = int((s_isg["2W_Forced_Call"] == "Within_Called").sum())
    isg_3w = int((s_isg["OpenKit_3Way_Call"] == "Within_Called").sum())
    bm_r = db.loc["OpenKit_RNA_EndToEnd"]
    bm_a = db.loc["Exact_134ADT_Labels"]

    p1 = (
        "鉴于 12 态 E-MTAB-10026 面板不含单臂支持不足状态（S_insuff），我们专门实施了独立队列验证，将 OpenKit 三分解"
        "与三类严格匹配的两分解基线并列比较——经典强制两分解（2W_Forced）、删除 S_insuff 细胞后重归一化共享比例的可弃权两分解"
        "（2W_DropReNorm），以及屏蔽 S_insuff 但不在 Berger IUT 中纳入 Y_d^unident 的双项 IUT 基线（2W_Shared2IUT）——全程"
        "保持细胞标签 W、协变量 X 及 Smyth EB-IUT 后端完全一致（研究方法；补充说明 S6；附图 S6；附表 S51–S55）。纯状态内召回率"
        "（PureWithin_WTop20）严格仅以真实状态内基因为分母，并辅以独立分层逐态供者 OLS 真值（Indep_WTop20）；零阳性情景"
        "（N_Unident = 0）标注为不可估计（N/E）。在骨髓 BMMC CaseOnly_EmergentState（附表 S55；附图 S6A–B）中，OpenKit 三分解"
        f"在端到端 RNA 迁移下将 20% 覆盖不可辨识误归因相对三类基线减半（{bm_r.loc['2W_Forced','Unident_FC_Cov20']*100:.1f}% / "
        f"{bm_r.loc['2W_DropReNorm','Unident_FC_Cov20']*100:.1f}% / {bm_r.loc['2W_Shared2IUT','Unident_FC_Cov20']*100:.1f}% → "
        f"{bm_r.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}%），在精确 134-ADT 标签下彻底降至 "
        f"{bm_a.loc['OpenKit_3Way','Unident_FC_Cov20']*100:.1f}%。在天然零删除外周血情景（N_Unident = 0，不可辨识率 N/E；涵盖 "
        "E-MTAB-10026 CD14_Mono_CD169hi 连续干扰素激活亚态、临床 51 亚群及 Wilk 激活粒细胞）中，OpenKit 三分解显著提升纯状态内排序"
        f"（CD169hi PureWithin_WTop20 {pct('EMTAB_Pure192ADT_CD169hi','2W_Forced','PureWithin_WTop20')}/"
        f"{pct('EMTAB_Pure192ADT_CD169hi','2W_DropReNorm','PureWithin_WTop20')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','PureWithin_WTop20')}，Indep_WTop20 "
        f"{pct('EMTAB_Pure192ADT_CD169hi','2W_DropReNorm','Indep_WTop20')} → "
        f"{pct('EMTAB_Pure192ADT_CD169hi','OpenKit_3Way','Indep_WTop20')}，救回 ISG15、MX1、OAS1："
        f"{isg_2w}/{len(s_isg)} → {isg_3w}/{len(s_isg)}；附表 S54），并与 2W_Shared2IUT 高度一致。"
    )

    p2 = (
        "在 E-MTAB-10026 四项受控纯抗体不对称支持谱系（Platelet_CD41、Plasmablast、RBC_CD235ab 及 CD14_Mono；附图 S6A–D；"
        "附表 S51–S52）上，OpenKit 三分解在 21 块对称刀切法下相对 2W_DropReNorm 取得显著 PureWithin_WTop20 提升（Plasmablast "
        "+13.9 pp、RBC +21.4 pp、CD14_Mono +47.7 pp；21/21 块全胜），同时避免了 2W_DropReNorm 在名义 BH FDR ≤ 0.05 下的 "
        "190/716 例 CD14_Mono 不可辨识误报。在主要单臂 CD14_Mono（N_Unident = 716）上，OpenKit 三分解相对 2W_Shared2IUT 展现出独特优势："
        f"将 Unident_FC@20% 由 23.3%（2W_Forced）、19.2%（2W_DropReNorm）及 14.3%（2W_Shared2IUT）彻底清零至 0.0%（相对 "
        f"2W_Shared2IUT {jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_UnidFC20_pp','CI95_UnidFC20_Lo','CI95_UnidFC20_Hi')}，"
        "21/21 胜）并恢复精确总量守恒（对照 2W_Shared2IUT 最大误差 0.84；Indep_WTop20 为 40.3% 对 30.7% DropReNorm 与 44.9% "
        "Shared2IUT [−4.5 pp 无显著差异]）。正如单纯形稀释叠加 Y_d^unident 纳入 Berger IUT 所预期，高方差单臂区室以名义 BH FDR ≤ 0.05 "
        "灵敏度收缩换取零不可辨识误报（Plasmablast 71.0%/74.5% → 56.7%；RBC 77.0%/72.4% → 11.9%；CD14_Mono 37.2%/81.4% → 0.0%；"
        "临床 51 亚群 53.7%/51.9% → 35.6%；附图 S6C）。"
    )

    p3 = (
        "尤为关键的是，我们在纯抗体 CD14_Mono 敲除上的初始 RNA 迁移检查（附表 S53）暴露了一项实际边界：在 O(1) 绝对支持门槛"
        "（每臂 ≥ 10 细胞且 ≥ 2 供者；min_group_prop = 0.0）下，全部五种 RNA 架构均未触发 S_insuff（OpenKit Unident_FC@20% = 18.5%，"
        "9 例 FDR ≤ 0.05 误报）。交叉核查揭示了两类截然不同的原因（附表 S57）：首先，在纯抗体敲除后健康臂仍被 RNA 预测为 CD14_Mono 的 "
        "1,220 个细胞中，93.3%（1,138/1,220）在作者多模态聚类中本就是真实的 CD14 单核细胞（仅因表面抗体略低于严格阈值而未被移除，致 "
        "q_ctrl = 3.00%）；其次，即便同时移除全部多模态 CD14 单核细胞使健康臂仅剩纯 RNA 跨谱系误分（82/40,378 细胞，0.203%），这 82 个"
        f"细胞依然在全部六种 RNA 架构下击穿了 O(1) 10 细胞门槛（OpenKit Unident_FC@20% = "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'Unident_FC_Cov20')*100:.1f}%、"
        f"FAR@10% = {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'FAR10')*100:.1f}%、"
        "3 例 FDR ≤ 0.05 误报；scAdam 1-Bin 达 28 例）。在 openkit-sc v2.1.0 中启用比例自适应支持参数 min_group_prop = 0.005（每臂均值"
        "占比 ≥ 0.5%，默认保持 0.0 完全向后兼容）后，该大队列难题在全部 6/6 RNA 架构下迎刃而解：CD14_Mono 稳定触发 S_insuff，"
        "将 6/6 架构的 Unident_FC@20% 全部清零至 0.0%（OpenKit 30.2% → 0.0%）、N_Unident_FDR05 全部清零至 0（scAdam 1-Bin 28 → 0），"
        f"将 OpenKit FAR@10% 由 82.7% 压降至 {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}%"
        f"（AURC {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'AURC'):.4f} → "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'AURC'):.4f}），并将 PureWithin_WTop20 由 "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'PureWithin_WTop20')*100:.1f}% 跃升至 "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'PureWithin_WTop20')*100:.1f}%（守恒误差 "
        "9.58 × 10⁻¹⁶）。进一步在未删减的天然 96 供者 E-MTAB-10026 上开展事后敏感性分析（附表 S57）发现：健康供者天然仅含 0.14% 浆母细胞"
        "（59 vs 3,376 COVID 细胞，14.9 倍扩增）及 0.18% OOD_4；设置 min_group_prop = 0.005 隔离上述极稀疏单臂区室后，全部 6/6 架构在两套 "
        "192-ADT 真值下同步显著改善——OpenKit 开放集模式 FAR@10% 由 40.0% 降至 "
        f"{s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}%（CanonicalGate；FDR ≤ 0.05 FAR "
        f"48.4% → {s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'FAR_FDR05')*100:.1f}%；去标记基因集 46.5% → "
        f"{s57_val('Natural_96d_CanGate','MarkerExcluded','OpenKit_Open',0.005,'FAR10')*100:.1f}%）及由 43.0% 降至 "
        f"{s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}%（CrossSite；FDR FAR 51.5% → "
        f"{s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'FAR_FDR05')*100:.1f}%），内置封闭模式达 "
        f"{s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Closed',0.005,'FAR10')*100:.1f}% / "
        f"{s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Closed',0.005,'FAR10')*100:.1f}%，清除了 51 例非免疫球蛋白类的分泌/线粒体/"
        "蛋白酶体假阳性并使 PureWithin_WTop20 提升 +7.2 至 +8.3 pp。跨队列特异性核查（附表 S57）证实 BMMC 在 0.005 下完全不变（Omit16 "
        "0.31%，Emerg4 7.04%），而小样本 Wilk 13 供者（n_ctrl = 6）在 0.005 下会过度隔离共享浆母细胞（FAR@10% 3.3% → 18.7%；0.002 下不变），"
        "确立了清晰规则：小队列（n_arm < 20）维持默认 min_group_prop = 0.0，大队列（n_arm ≥ 20）启用 0.005。"
    )

    return [
        ("独立真实人类队列 S_insuff 验证与比例自适应端到端 RNA 救济", p1),
        (None, p2),
        (None, p3),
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
    "在多供者单细胞队列中，当患病组织存在参考图谱缺失状态、跨平台偏移或单臂支持不足区室时，分离细胞组成偏移与状态内固有转录调控常告失效。"
    "OpenKit（openkit-sc）是一套面向不完整/跨平台临床队列的防御性开放集三分解核算框架，整合全转录组文库 CP10K 归一化、球面分布外（OOD）门控、"
    "供者和谐化多簇 OOD 细分、带比例自适应支持（min_group_prop）的单臂隔离（S_insuff），以及任意协变量下的精确三分解守恒恒等式（≤1.24×10⁻¹⁴）。"
    "跨 9 套人类体系（340 名供者、1,279,832 个细胞）评测中，OpenKit 取得参考锚定方法最低的九情景平均误差（12.48%），将骨髓缺失误差由 24.6% 降至 0.31%，"
    "在 min_group_prop = 0.005 下将大队列端到端 RNA CD14 单核细胞串漏清零（30.2%→0.0%），并在 33 秒纯 CPU 内界定高覆盖适用边界。"
)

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
        "footnote": "§供者去重说明：第 1 行与第 8 行均源自 Hao 等 GSE164378 [23] 的同一批 8 名志愿者（P1–P8），扣除重叠后精确为 340 名去重供者（跨越 17 个公开数据集构成的 9 套人类基准体系 / 10 套测序队列）。*标记为预锁定回顾性外部验证队列（第 7 行：Binvignat 等 [57]，CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b）。†标记为建模前时间戳锁定的盲态外部验证队列（协议 SHA256 = ffca4b46... 与 1a6f46ab...；GSE228597 因 100% 病例–批次共线性已于建模前排除）；并列报告 CrossSite 与 CanonicalGate 两套蛋白真值。‖脊柱 IVDD 含 7 个手术发现队列、外部手术 GSE153066 与外部尸体髓核 GSE230809。全部输入 SHA256 清单见附表 S45。"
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
            ["E-MTAB CanGate‡（纯抗体）", "OpenKit（单箱模式）", "+5.67 [−3.52, +14.86]", "+4.34 [−4.75, +13.43]", "+0.0250 [−0.0036, +0.0536]", "0/21"],
            ["E-MTAB CanGate‡（纯抗体）", "Harmony 3-Way", "+5.33 [−8.30, +18.96]", "+5.67 [−7.68, +19.02]", "+0.0306 [−0.0314, +0.0926]", "0/21"],
            ["E-MTAB CanGate‡（纯抗体）", "全队列伪体 PB", "+11.33 [−7.06, +29.72]", "+8.34 [−4.00, +20.68]", "+0.0526 [−0.0162, +0.1214]", "0/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "scANVI OpenOOD§", "+1.00 [−4.36, +6.36]", "0.00 [−3.55, +3.55]", "+0.0019 [−0.0033, +0.0071]", "0/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "scAdam OpenOOD§", "+2.00 [−7.15, +11.15]", "+1.50 [−2.88, +5.88]", "+0.0016 [−0.0062, +0.0094]", "0/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "scAdam 1-Bin§", "+5.33 [−4.15, +14.81]", "+1.34 [−3.53, +6.21]", "+0.0012 [−0.0212, +0.0236]", "9/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "OpenKit（单箱模式）", "+4.33 [−3.68, +12.34]", "+1.34 [−5.01, +7.69]", "+0.0019 [−0.0087, +0.0125]", "0/21"],
            ["E-MTAB CrossSite‡（192-ADT）", "全队列伪体 PB", "+3.00 [−9.64, +15.64]", "−2.16 [−13.17, +8.85]", "−0.0196 [−0.0747, +0.0355]", "21/21"],
        ],
        "footnote": "报告未截断的正态近似刀切法 95% 置信区间。*三项预锁定回顾性外部队列；†OpenKit、Harmony 与 CellTypist 均在每个块内从零重跑（附表 S37–S39）。‡盲态 E-MTAB-10026 在默认 min_group_prop = 0.0 下报告（附表 S46–S47；事后 min_group_prop = 0.005 敏感性见附表 S57），“OpenKit（单箱模式）”指同一 openkit-sc 包内置的 n_ood_clusters = 1 消融模式。§GPU scANVI/scPoli/scAdam 与 LOO-13 Scanpy 切分全队列上游预测后逐块重算定理 2。"
    },
    "Table_3": {
        "title": "表 3. 16 种统一口径方法在九大高信号基准情景上的零缺失总榜（按九情景平均 FAR@10% 升序排列）。",
        "headers": ["方法名称", "架构类型", "均 FAR@10%", "均 FAR@20%", "均 AURC", "BMMC 缺失16", "BMMC 完整10", "Wilk 微孔", "GSE155673", "Liu 46d AURC", "RA 自然 AURC"],
        "rows": [
            ["OpenKit", "开放三分解 CPU", "12.48%", "21.18%", "0.3952", "0.9%", "7.5%", "2.3%", "15.0%", "0.2788", "0.5639"],
            ["kNN Nbhd DE", "无参考 kNN", "12.66%", "20.80%", "0.3920", "0.4%", "7.0%", "4.0%", "17.0%", "0.2879", "0.5920"],
            ["scANVI OpenOOD", "GPU 深度开放", "13.06%", "22.46%", "0.4016", "2.9%", "5.4%", "3.0%", "8.3%", "0.2775", "0.5756"],
            ["scANVI 1-Bin", "GPU 深度单箱", "14.09%", "23.33%", "0.4076", "7.5%", "5.4%", "3.7%", "11.3%", "0.2787", "0.5760"],
            ["scPoli Closed", "GPU 深度封闭", "14.59%", "24.28%", "0.4157", "5.3%", "7.6%", "1.0%", "20.0%", "0.2763", "0.5712"],
            ["scPoli 1-Bin", "GPU 深度单箱", "15.14%", "24.37%", "0.4209", "6.6%", "8.1%", "19.7%", "8.3%", "0.2769", "0.5709"],
            ["scPoli OpenOOD", "GPU 深度开放", "15.79%", "25.38%", "0.4234", "3.6%", "7.5%", "5.3%", "31.3%", "0.2844", "0.5724"],
            ["Simple 1-Bin", "单箱未知态", "15.87%", "25.24%", "0.4237", "24.4%", "8.3%", "4.3%", "11.0%", "0.2743", "0.5715"],
            ["Harmony 3-Way", "封闭三分解", "16.26%", "25.81%", "0.4241", "4.5%", "8.0%", "9.3%", "30.3%", "0.2844", "0.5731"],
            ["CellTypist 3-Way", "封闭三分解", "16.68%", "26.80%", "0.4348", "14.1%", "10.2%", "6.0%", "28.7%", "0.2985", "0.5667"],
            ["Hard LogReg", "封闭三分解", "17.71%", "27.42%", "0.4346", "15.1%", "8.8%", "2.7%", "31.0%", "0.2731", "0.5729"],
            ["SingleR 3-Way", "封闭三分解", "18.61%", "28.35%", "0.4420", "15.0%", "4.4%", "6.7%", "38.7%", "0.2775", "0.5671"],
            ["scANVI Closed", "GPU 深度封闭", "18.91%", "28.24%", "0.4370", "14.5%", "8.8%", "3.0%", "37.3%", "0.2749", "0.5746"],
            ["Scanpy 3-Way", "封闭三分解", "19.26%", "28.56%", "0.4394", "13.4%", "11.4%", "11.0%", "30.0%", "0.2734", "0.5765"],
            ["RefPCA-Uncal", "未校准 Ref-PCA", "20.55%", "28.52%", "0.4358", "11.2%", "9.4%", "10.3%", "10.7%", "0.3041", "0.6317"],
            ["全队列伪体 PB", "总表达差异基线", "39.28%", "46.25%", "0.5630", "69.5%", "68.7%", "52.0%", "49.3%", "0.2876", "0.5790"],
        ],
        "footnote": "全部 16 种方法共享同一全转录组文库 CP10K 输入、供者设计及（全部 14 种状态锚定方法的）精确一致定理 2 三分解 EB-IUT 后端。均值覆盖全部 9 项高信号情景（完整 16×10 矩阵见附表 S32–S34 及附图 S1A、S2）；稀疏信号 GSE164378 单独报告于图 6A 与附表 S24。"
    },
    "Table_4": {
        "title": "表 4. 纯 CPU 运行耗时拆分（一次性参考拟合 vs 拟合后查询扩展）、定理 2 守恒误差与工程部署指南。",
        "headers": ["基准环节 / 运行阶段", "规模与设计矩阵", "耗时 / 守恒误差", "部署建议与适用边界"],
        "rows": [
            ["一次性参考模型拟合", "10,000 Liu / 15,916 Hao PBMC", "9.36 s / 14.95 s（每参考一次）", "跨任意多套查询队列无限复用（附表 S42）"],
            ["拟合后查询扩展（5k → 80k）", "3k 基因，46d（~COVID+Age+Sex）", "0.352 s → 4.693 s（β 误差 ≤ 1.55×10⁻¹⁵）", "线性 O(N) 纯 CPU 扩展（0.59 s / 万细胞；附表 S41）"],
            ["盲态 96 供者端到端", "214,362 PBMCs（~COVID+Site+Sex+Age）", "32.6 s 单线程 CPU（7.5 s 拟合）", "较 GPU scANVI 快 4.4×，较 scPoli 快 52.6×"],
            ["配对纵向守恒控制", "49.1k 细胞，8×2（~Day2+Donor）", "β 误差 1.85×10⁻¹⁵；0 例 FDR≤0.10", "稀疏信号（85 TP）：采用 FDR 弃权而非强取前 10%"],
            ["脊柱 IVDD 协变量守恒", "GSE230809（~Deg+Age）/ GSE153066（+Sex）", "β 误差 6.99×10⁻¹⁵ / 1.24×10⁻¹⁴", "核查协变量重叠度；n ≤ 16 时遵循 FDR 弃权"],
            ["谱系缺失 / 跨平台迁移", "BMMC、Seq-Well、MARS-seq、RA", "enable_ood=True（默认）；距离 OOD ≤1.65%", "核心防御场景；谱系缺失误差较 SingleR 降 20 倍"],
            ["大队列不对称支持（n_arm ≥ 20）", "E-MTAB-10026（96 供者）", "min_group_prop=0.005（误差 ≤ 1.33×10⁻¹⁵）", "彻底清零 RNA CD14 串漏（30.2%→0.0%；附表 S57）"],
            ["高覆盖参考（>92%）/ 无图谱", "BMMC 完整、E-MTAB / 从头 Leiden", "enable_ood=False（35.0%→24.7%）/ 0.50% BMMC", "高覆盖切封闭模式；无参考时 Leiden 接入定理 2（附表 S58）"],
        ],
        "footnote": "全部纯 CPU 耗时无 GPU 加速（附表 S41–S42、S45–S46）。核心基准运行于冻结 openkit-sc v2.0.0（Zenodo 10.5281/zenodo.24688734）；v2.1.0 增加完全向后兼容的 enable_ood、min_group_prop 与 donor_weights 接口（附表 S57–S58）。"
    },
    "Table_5": {
        "title": "表 5. openkit-sc 冻结实现规范（v2.0.0 核心及向后兼容 v2.1.0 扩展）与评估规则明细。",
        "headers": ["模块 / 协议层级", "代码位置", "精确参数与实现规范", "验证与边界说明"],
        "rows": [
            ["五头校准集成（G1–G5）", "transfer.py:87–245", "G1 未中心化行 L2 余弦；G2 数据集内列 z-score（[−8,8]）行 L2 余弦；G3/G4 球面 PCA（≤40 PC）LogReg 与 MLP；G5 参考标准化 PCA LogReg（≤15k 均衡细胞）", "min(n_ref_d, 4) 供者折校准温度 T_g；w_ref = clip((agree−0.55)/0.30, 0, 1)×0.20"],
            ["球面 OOD 门控", "transfer.py:235–364", "d_cos = 0.5(1−cos_PCA) + 0.5(1−cos_G2)；跨供者 98% 分位 q_ref；z_ref = max((q_ref−m_ref)/MAD_ref, 2.0)", "高置信锚点 A={max p_ens ≥ 0.70}，|A|≥200 重中心化 τ_query；联合 OOD：d_cos>τ_query 或 max p_ens<0.55"],
            ["OOD 细分与运行模式", "pipeline.py:28–245", "enable_ood=True（默认）：N_ood ≥ 100 触发（≤800 基因，≤15 PC，供者 Harmony 8 轮，nc ≤ 4）；enable_ood=False 为封闭模式（K_open = K_ref）", "零细胞删除；高覆盖 >92% 参考切换 enable_ood=False（图 6D）"],
            ["双臂支持与供者加权", "inference.py:320–515", "S_shared 要求双臂细胞权 ≥ 10.0、臂占比 ≥ min_group_prop（默认 0.0；大队列 n_arm ≥ 20 推荐 0.005）且 ≥ min(2, n_arm) 供者各 ≥ 2.0 细胞；可选正供者权重 donor_weights（WLS）", "OLS 守恒误差 ≤ 1.24×10⁻¹⁴，WLS 守恒误差 ≤ 3.84×10⁻¹⁵（附表 S58）"],
            ["1× 主导 IUT 检验", "inference.py:515–555", "1× 严格幅值主导 |β_within| > max(|β_shift|, |β_unident|)（配对差值 Y_wi ± Y_sh 与 Y_wi ± Y_unid）", "活跃基因 Smyth EB 调节 t；p_dom,within = clip(2·min(p_w,pos, p_w,neg), 0, 1) 直接输入 BH-FDR"],
            ["基准真值标注器", "inference.py:755–770", "评估边界（mag_thresh = 0.15）：1.5× 判定 Comp/Within，1.25× 判定 Unident，全 <0.075 为 Null", "辅以独立分层 OLS Indep_WTop20（附图 S6）与从头 Leiden+voom EB（附表 S58）交叉验证"],
            ["并列安全风险–覆盖率", "inference.py:830–903", "稳定归并降序排序，并列块取确切块均值，40 网格梯形积分 AURC（5%–100%）", "名义 BH FDR 零调用（N_Called = 0）时经验 FAR 严格标 N/A"],
            ["版本与可复现范围", "附表 S45；GitHub/Zenodo", "单线程 BLAS 1/1/1/1 逐比特复现（BMMC Fold A max|diff|=0.0）；v2.0.0 SHA256 = d385d5b1...；v2.1.0 SHA256 = f0602058...", "全部 8/8 单元测试与独立 /tmp 验证脚本通过（附表 S1–S58）"],
        ],
        "footnote": "v2.0.0 冻结核心永久归档于 Zenodo（https://doi.org/10.5281/zenodo.24688734）；向后兼容的 v2.1.0 归档于 GitHub（https://github.com/babarose2023/openkit-sc）。"
    },
}

SECTIONS_ZH = [
    (
        "背景介绍",
        [
            (
                None,
                "多供者单细胞 RNA 测序（scRNA-seq）已在人类疾病队列中广泛用于病例–对照转录组分析 [1–4]，但几乎每项队列研究都面临一项根本性的归因难题："
                "当某个基因在全组织水平呈现组间丰度变化时，它究竟源于细胞状态内部固有的转录调控、细胞类型比例漂移引发的组成混杂，还是来自仅在单一实验臂中具备充分供者支持的"
                "不可辨识状态贡献？[5–8]。经典的供者水平伪体差异表达工具（DESeq2、edgeR、limma-voom、muscat）虽可抑制细胞级伪重复 [5, 9–13]，"
                "但未分层的全队列伪体（Whole-cohort PB）对比仍会混杂细胞组成与状态内调控 [6, 14]；而差异丰度工具（scCODA、Milo、DAseq、MELD、sccomp）[15–19]"
                "与邻域差异表达工具（miloDE）[20] 均无法在任意临床协变量下对具名生物学状态给出代数精确守恒的供者级总量分解恒等式。"
            ),
            (
                None,
                "在常规参考锚定流程中，研究者借助 Seurat、Harmony、Scanpy ingest、SingleR、CellTypist、Symphony、Azimuth、scArches、scANVI、scPoli "
                "或新兴开放集未知细胞分类器 scAdam（scParadise）[21–32] 将查询细胞映射至健康图谱后进行分层伪体分析。然而临床病变组织频繁打破封闭世界假设 [33–35]，"
                "常浸润健康图谱缺失的粒细胞、血小板、红细胞、恶性浆细胞或病理新发状态 [36–40]。强制封闭映射会将这些细胞强行吸收进邻近建模状态，制造伪状态内差异表达；"
                "而 scAdam 等分类器止步于细胞级注释，并未解决不对称供者支持下的基因归因问题。三项结构障碍长期制约开放集归因：（1）经典两分解 Kitagawa–Oaxaca–Blinder 恒等式"
                "[41–43] 会将缺乏双臂支持的单臂状态泄露进组成或状态内项；（2）将拒识细胞合并进单一“Unknown”箱会重建箱内组成混杂；（3）跨测序平台偏移（10x 3' 迁移至 Seq-Well、"
                "MARS-seq、10x 5' 或多批次临床外周血）会扭曲参考 PCA 欧氏距离并饱和距离门控 [44–46]。此外，年龄、性别、批次与配对混杂会破坏事后校正的守恒性 [39, 47–49]，"
                "仅依赖 RNA 标签评估归因亦存在循环性风险 [50, 51]。"
            ),
            (
                None,
                "本文提出 OpenKit（Python 包 openkit-sc），一套专为不完整参考图谱、跨平台迁移与不对称供者支持临床队列打造的防御性开放集三分解线性 CP10K 核算框架——"
                "旨在避免灾难性误归因与不可辨识泄露，与基于计数的分层伪体差异表达流程形成互补，而非在完整同平台图谱上替代封闭映射器。OpenKit 融合全转录组文库 CP10K 归一化、"
                "带比例自适应支持（min_group_prop）的单臂状态显式隔离（S_insuff）、数据集内标准化球面余弦 OOD 门控五头集成 [52, 53]、组盲供者和谐化多簇 OOD 细分"
                "（零细胞删除），以及协变量校正后的精确三分解守恒恒等式（定理 1–2）和 Smyth 经验贝叶斯调节 t 检验 [54] 与 Berger 双侧 1× 交并主导检验（IUT）[55]。"
                "我们在涵盖 17 个公开数据集（9 套人类基准体系 / 10 套测序队列、340 名去重供者、1,279,832 个质控细胞及 4 套正交 CITE-seq [56] 表面蛋白队列）上，将 OpenKit "
                "与 15 种统一口径 CPU/GPU 方法、scAdam [32]、从头 Harmony + Leiden 分层伪体 DE、供者加权最小二乘（WLS）及匹配两分解基线全面对比"
                "（表 1；附加文件 1：补充说明 S1–S7 与附图 S1–S6；附加文件 2：附表 S1–S58）。"
            ),
        ],
    ),
    (
        "研究结果",
        [
            (
                "开放集三分解架构、S_insuff 隔离与同模型消融",
                "OpenKit 以四阶段纯 CPU 流程接收无疾病标签的参考图谱与携带任意协变量设计矩阵 X = [1, cond, Z] 的多供者查询队列（图 1A；完整代码规范见研究方法）。"
                "阶段 1 基于全转录组总 UMI 计算全库 CP10K 并筛选 1,200 个共享高变基因；阶段 2 通过供者交叉验证校准的五头集成（G1–G5）与高置信锚点重中心化球面余弦距离 "
                "d_cos（联合门控 d_cos > τ_query 或 max p_ens < 0.55）识别分布外细胞；阶段 3 在 N_ood ≥ 100 时执行组盲供者和谐化多簇 OOD 细分（k_ood ≤ 4，零细胞删除；"
                "高覆盖参考可通过 enable_ood=False 切入内置封闭模式），并将全部状态划分为双臂充分支持集 S_shared（满足细胞数、供者数及可选 min_group_prop 门槛）与 "
                "S_insuff；阶段 4 通过共享线性投影实现供者级与系数级精确三分解守恒 β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff)"
                "（误差 ≤ 1.24 × 10⁻¹⁴；附图 S1B），并配合 Smyth EB 调节 t [54] 与 Berger 1× IUT 主导检验 [55]。"
            ),
            (
                None,
                "图 1B 阐释了隔离 S_insuff 的必要性：当新发病理态 S3* 仅出现在病例组时，经典两分解会将其特异标志物泄露至组成或状态内项，而 OpenKit 将其隔离于 "
                "β̂_unident 内并清晰弃权。在骨髓 BMMC CITE-seq（GSE194122；90,261 细胞，9 供者，134-ADT 真值）[58] 的 CaseOnly_EmergentState 情景上，将两分解升级为"
                "匹配三分解降低了 5/7 种迁移架构的 20% 覆盖不可辨识误归因——使 OpenKit 减半（14.3% → 7.0%；单线程统一审计 13.6% → 6.8%；附表 S1、S55），而封闭 SingleR "
                "与 Hard LogReg 因对照臂误分未触发 S_insuff 而无变化（图 1C）。"
            ),
            (
                None,
                "单线程锁定的同模型 2×2 消融（图 1D–E；附表 S43–S44）无跨模型混杂地拆解了核心模块：在 BMMC 16 项缺失情景（图 1D）中，封闭模式 FAR@10% 达 15.1%，单箱 "
                "Unknown 恶化至 24.6%（混杂缺失髓系与 B 谱系），而供者和谐化多簇 OOD 将误差压降至 0.31%（多线程总榜 0.9%，附表 S4）。在跨平台 Wilk Seq-Well 五随机种子"
                "轨迹（图 1E）中，锚点重中心化在 5/5 种子下将距离门控触发率压低 13.0 倍（23.1% → 1.8%）、联合 OOD 减半（27.3% → 12.2%）并显著改善单箱误差（7.5% → 4.9%），"
                "但在多簇分支中使 Seq-Well 误差由 1.3% 略升至 2.9%（而在 GSE155673 上改善或持平：14.1% → 12.9%）。"
            ),
            (
                None,
                "在 20 次均衡 4v4 BMMC 全局零假设置换（60,000 检验；附图 S1C；附表 S3）中，p_within < 0.05 贴合 5% 名义水平（4.91% ± 0.70%），Berger 1× IUT 保持保守"
                "（0.65%），名义 BH FDR ≤ 0.05 零假发现（0.00%）。在真实 96 供者 E-MTAB-10026 比例与协变量上开展的 20 重复已知注入半合成压力测试（80% 未注入基因 δ_within ≡ 0，"
                "20% 注入 1.45× 状态内变化；附表 S56）进一步验证：单臂浆母细胞下 OpenKit 名义 FDR ≤ 0.05 未注入经验 FDP 为 0.37%（检出率 83.7%，对比全队列 PB 6.46%）；"
                "单臂 CD14_Mono 下 OpenKit 与 2W_Shared2IUT 跨 20 次重复均实现 0.0 例未注入误报（0.00% FDP 对比 PB 34.12%），以检出率（32.1% 对 47.7%）换取零泄露。"
            ),
            (
                "人类骨髓中的防御性谱系缺失保护与完整参考权衡",
                "在 BMMC GSE194122 上，真值严格源自 134 种表面蛋白抗体（CLR），全部 16 种方法仅接收跨中心未见供者 RNA [58]。在 Fold A 同时缺失髓系与 B 谱系（n = 4,515；"
                "图 2A–B）时，OpenKit 将 78.5% 缺失 B* 细胞路由至 OOD_3、66.7% 缺失 Myeloid* 路由至 OOD_1/OOD_4，同时保持 Erythroid/HSPC/NK 85.0%–92.7% 的对角保真度"
                "（42%–43% RNA 模糊的初始 CD4/CD8 T 细胞良性分流至 OOD_2）。"
            ),
            (
                None,
                "将谱系缺失（图 2C，16 组合）与完整参考（图 2E，10 组合）在同一 FAR@10% 尺度上下对齐清晰展现了 OpenKit 的防御定位（附表 S4–S5）：在跨中心 Fold A 缺失下，"
                "OpenKit 误差仅 1.5%（两折均值 0.9%）——较 SingleR（29.6% Fold A，15.0% 均值）低近 20 倍，且远低于 CellTypist（27.8%）、scANVI Closed（28.3%）、Simple 1-Bin"
                "（43.2%）、全队列 PB（68.3%）、Harmony（8.7%）与 GPU scANVI/scPoli OpenOOD（5.7%/7.2%）；反观零缺失完整同平台参考（图 2E），SingleR（4.4%）与 scANVI OpenOOD"
                "（5.4%）略低于 OpenKit（7.5%），突显 SingleR 3.1 pp 的完整参考微弱优势一旦面对临床图谱缺失即会放大 20 倍崩溃。"
            ),
            (
                "球面 OOD 门控在五项跨平台迁移中抑制距离饱和",
                "将 10x 3' 健康 PBMC 参考 [23] 迁移至 Wilk Seq-Well 微孔 COVID-19 队列（44,721 细胞，13 供者）[36]（图 3A）显示，未校准参考 PCA 基线（RefPCA-Uncal）"
                "距离门控泛滥至 73.5%，而 OpenKit 锚点重中心化球面门控将其压低 44 倍至 1.65%（联合 OOD 12.1%）。跨全部五项跨平台迁移（图 3B；附表 S6），距离门控均骤降"
                "（Seq-Well 73.5%→1.65%，多批次 RA 52.0%→1.49%，10x 5' Liu 39.3%→0.21%，MARS-seq 20.5%→0.00%，5' 疫苗 3.3%→0.61%），MARS-seq 稀疏数据经置信门控将"
                "恶性浆细胞分流至 OOD（71.6%）并将 AURC 由 0.0581 改善至 0.0395。在 Wilk 中全部 4 种未建模谱系（RBC*、Platelets*、Granulocytes*、γδ T*）位列 OOD 富集前四（图 3C）。"
            ),
            (
                None,
                "留一供者刀切法森林图（图 3D；表 2；附表 S8–S13）证实跨平台方向性收益：Wilk（n = 13）上 OpenKit FAR@10% 仅 2.3%（AURC 0.371），胜过 Harmony（9.3%，12/13 胜）、"
                "CellTypist（6.0%，13/13）、scPoli OpenOOD（5.3%，11/13）、Scanpy（11.0%）与全队列 PB（52.0%），并在 AuthorFine20 位列 #3/13（3.0%，附图 S4B）。同平台 10x 3' "
                "GSE155673（n = 12）[37] 上，OpenKit（15.0%）显著优于 Harmony（30.3%）、CellTypist（28.7%）、scPoli OpenOOD（31.3%）与 PB（49.3%），而 GPU scANVI OpenOOD（8.3%）领先点估计。"
            ),
            (
                "三项预锁定回顾性外部临床队列验证（148 名供者）",
                "在三套未参与调参的回顾性外部队列（288,587 细胞，148 供者；图 4A、C–D；表 2；附表 S14–S23、S37–S39）中：MARS-seq 66 供者骨髓瘤 [38] 上 OpenKit 在 613 例"
                "（B 谱系缺失 834 例；附图 S4A）名义 FDR ≤ 0.05 调用中取得 0.00% 经验 FAR（AURC 0.0395），优于 scPoli（0.0873）、CellTypist（0.0662，0 调用）与 scANVI OpenOOD"
                "（0.0549，1 调用），简单封闭基线 AURC 略低（0.0327–0.0394）。"
            ),
            (
                None,
                "在 10x 5' Liu 46 供者 COVID-19（~COVID+age+sex）[47] 中，OpenKit 将名义 FDR ≤ 0.05 经验 FAR 较全队列 PB 压低一半以上（24.8% → 11.5%；图 4C–D），拦阻 68.9%"
                "（226/328）PB 假阳性并 100% 排除 8/8 例纯组成基因（NRGN、TPM4、LST1、CUX1、LYN、UNC119、MPP1、FAM110A），确认 785 例状态内 DE（召回 64.2% 对 PB 81.4%；"
                "scANVI OpenOOD 以 11.0%/64.3% 略占帕累托优势）。在多批次 RA 36 供者外周血（~RA+sex+stage+batch）[57] 中，OpenKit 在自然（0.5639）与 Mono+B 缺失（0.5635）"
                "情景均居 16 方法 AURC 第一。每块从零重跑 OpenKit、Harmony 与 CellTypist 的对称删组刀切法（图 4A；表 2）显示对 Harmony/CellTypist 占多数块胜率（15–19/18–23），"
                "但单队列 95% CI 均跨零。"
            ),
            (
                "正交表面蛋白审计与盲态 96 供者 192-ADT 高覆盖运行边界",
                "在 GSE155673 纯 39-ADT 去标记基因集（图 4B；附表 S26–S27）上，多谱系缺失情景下 OpenKit 位列 #2/11（16.6%，仅次于同平台 GPU scANVI OpenOOD 13.0%，优于 Harmony "
                "23.9%、CellTypist 24.7%、scPoli 21.8% 及 PB 28.2%）；而缺少 CD41/CD235a 抗体的粗粒度 8 门自然真值下，全部开放集与 kNN 方法因粒度失配误差均高于封闭 8 态分类器。"
            ),
            (
                None,
                "其次，我们在 Stephenson E-MTAB-10026（96 名基线 ADT+ 供者，214,362 PBMCs，~COVID+Site+Sex+Age_z；Hao 8 态覆盖率 92.7%、12 态下 0 个 S_insuff；候选队列 GSE228597 "
                "[59] 因 100% 病例–批次共线性建模前排除；补充说明 S5）[49] 上实施时间戳锁定盲态验证，并列报告 CanonicalGate 与 CrossSite 两套蛋白真值（图 4A；附图 S5；表 2；"
                "附表 S46–S50）。OpenKit 单线程纯 CPU 耗时 32.6 s，远快于 RTX 5090 GPU scAdam（52.3 s [32]）、scANVI（142.4 s）与 scPoli（1,715.4 s）。纯 192-ADT OOD 富集将未建模"
                "Platelet_CD41*（42.4%）、MAIT_Va72*（23.8%）、HSPC_CD34*（23.2%）排名前三；所有开放集方法均干净排除 1.92× 扩增血小板标志物 TPM4（Harmony 与 PB 误报）并检出"
                "单核细胞干扰素基因 IFI44L 与 EPSTI1（scPoli 漏检）。"
            ),
            (
                None,
                "然而，在该 >92% 高覆盖天然队列且默认 min_group_prop = 0.0 下，OpenKit 开放集多簇模式强制前 10% 覆盖排名 #9/10（CanonicalGate 40.0% / FDR FAR 48.4%；"
                "CrossSite 43.0% / 51.5%），既未优于亦未在 ±2.0 pp 内等效于 scAdam 1-Bin（32.7%/37.7%；CanonicalGate ΔAURC = +0.0423 [+0.0045, +0.0801]）或 Harmony（34.7%/39.3%）。"
                "关键在于，在同一 openkit-sc 包内切换至内置封闭模式（enable_ood=False：35.0%/39.3%，FDR FAR 46.5%）或单箱模式（n_ood_clusters=1：34.3%/38.7%）即可在纯 CPU 上"
                "直接挽回 5.0–5.7 pp 误差，直接确立了图 6D 所示的 >92% 覆盖率切换边界。"
            ),
            *_v25_sinsuff_paragraphs_zh(),
            (
                "供者加权敏感性与从头 Harmony + Leiden 分层伪体差异表达对比",
                "为直接回应统计加权与经典从头聚类流程对比，我们在 E-MTAB-10026（96 供者，3.9× 细胞数跨度）、Wilk Seq-Well（13 供者）及 BMMC 全部 30 组合上开展了系统审计"
                "（附表 S58）。第一，通过 openkit-sc v2.1.0 可选 donor_weights 将默认等权供者 OLS 替换为按 √N_d 或 N_d 加权的共享 WLS 投影后，定理 2 守恒误差仍严格保持 "
                "≤ 3.84 × 10⁻¹⁵，状态内效应高度一致（Pearson r = 0.995–1.000 [E-MTAB/BMMC]、0.979–0.995 [Wilk]），且默认等权 OLS 在全部三套队列上持平或优于按细胞数加权的 "
                "WLS（E-MTAB CanGate 40.0% 对 44.3%；Wilk 3.3% 对 7.7%；BMMC Omit16 0.31% 对 0.29%），实证支持将每位供者作为等权独立生物重复 [5, 6]。第二，我们将严格组盲的"
                "从头 PCA + 供者 Harmony + Leiden 聚类（res = 0.5/0.8，零参考图谱）分别接入（a）经典精确度加权逐簇 log2 伪体 Smyth EB（limma-voom/muscat 范式，比例加权 Stouffer "
                "meta-t 与 Cauchy omnibus）及（b）OpenKit 定理 2 引擎（DeNovo_HarmonyLeiden_OpenKit3Way；附表 S58）。经典分层伪体在状态内主导的 E-MTAB-10026 上前 10% 排序极强"
                "（17.7% CanGate / 28.7% CrossSite），但因缺乏守恒组成对比而在名义 FDR ≤ 0.05 下触发 2,168–2,350 次调用（经验 FAR 高达 75.9%–83.7%，对照 OpenKit 48.4%–51.5% "
                "及 mgp=0.005 下 30.4%–36.7%），并在缺失/组成情景下大幅失效（BMMC Omit16 45.4%–54.3%、Emerg4 69.3%–69.5%、Wilk 27.7%–34.7%）。将同一套从头 Leiden 聚类直接接入 "
                "OpenKit 定理 2 引擎后，立刻恢复精确守恒（≤ 3.58 × 10⁻¹⁵）及 0.50% BMMC Omit16、29.0% Emerg4、6.7% Wilk 误差与 48.5%–49.2% E-MTAB FDR FAR——证明 OpenKit "
                "与无参考从头聚类完全兼容，而参考锚定模式进一步提供更快运行速度（19 s 对 30–56 s）与跨队列具名状态对齐。"
            ),
            (
                "人类椎间盘退变九队列临床压力测试：内皮审计与年龄混杂边界",
                "在由 9 个公开队列构成的人类椎间盘退变（IVDD）髓核图谱（374,508 细胞，54 名独立供者；7 个手术发现队列、外部尸体 GSE230809 与外部手术 GSE153066；图 5A–E；"
                "附表 S28–S31、S35–S36）[39, 48, 60–64] 上，原始 PECAM1⁺ UMI 检出在尸体 GSE230809 中极低（18/59,943 = 0.030%），而手术发现与 GSE153066 分别为 4.23% 与 5.23%。"
                "未中心化封闭迁移将 88.1% 的 GSE230809 细胞误判为内皮细胞，OpenKit 封闭模式压降至 8.23%、开放模式降至 1.15%（80.68% 联合 OOD 路由至 ≤ 4 亚簇）；而在手术 GSE153066 "
                "中仅分配 0.43%，提示极端组织差异下可能存在 OOD 过度拒识。"
            ),
            (
                None,
                "遵循预锁定外部复制协议（图 5C；附表 S31），GSE230809 两项主终点均落于负值区间且低于 +0.10 门槛（ΔR = −0.0885 与 −0.1367），触发阴性复制边界报告。"
                "供者精确年龄（图 5D；附表 S36）暴露健康对照（21–27 岁）与退变组（37–68 岁）存在 10 年零重叠断层，~Deg + Age 校正（守恒误差 6.99 × 10⁻¹⁵）致名义 p_dom < 0.05 基因"
                "由 804 锐减至 449（0 例 FDR ≤ 0.05），证实年龄与退变无法分离。在年龄部分重叠的 GSE153066（~Deg + Age + Sex，守恒误差 1.24 × 10⁻¹⁴）中，前 6 个蛋白编码基因"
                "（NAB1、AKIRIN1、DNAJB6、GSDMD、RRM2B、AFF4；p_dom = 0.015–0.020；图 5E）均属探索性候选（全基因组 BH FDR = 1.00）。"
            ),
            (
                "稀疏配对对照、九情景帕累托前沿、CPU 扩展性与部署工作流",
                "在跨化学配对纵向疫苗对照（GSE164378 10x 5' + 54-ADT，同一批 8 名志愿者 P1–P8，49,147 细胞，~Day2 + Donor；图 6A；附表 S24–S25、S40）[23] 中，仅 85/3,000（2.8%）"
                "基因为真实状态内信号，强取前 10% 存在 71.7% 理论误报下界；而在名义 BH FDR ≤ 0.10 下，OpenKit、Harmony、scANVI 与 scPoli 均稳健弃权（0 次调用，经验 FAR N/A，"
                "守恒误差 1.85 × 10⁻¹⁵），而全队列 PB 触发 44 次调用（经验 FAR 63.6%）。"
            ),
            (
                None,
                "综合九大高信号基准与 16 种方法（表 3；图 6B；附图 S1A、S2；附表 S32–S34），OpenKit 取得全部 16 方法最低的九情景平均 FAR@10%（12.48%），并在 14 种参考锚定"
                "方法中全面位居平均 FAR@10%（12.48%）、FAR@20%（21.18%）与 AURC（0.3952）第一（无参考 kNN Nbhd DE 均值 20.80%/0.3920 略优但多批次外周血 RA 退化至 0.5920 且"
                "缺乏具名三分解守恒）。OpenKit 一次性参考拟合耗时 9.36 s（10k Liu）或 14.95 s（15.9k Hao），拟合后查询呈线性 O(N) 纯 CPU 扩展（80,000 细胞仅 4.69 s；图 6C；表 4）。"
                "图 6D 总结了 openkit_decompose_anndata() 实用流程：高覆盖 >92% 参考切换 enable_ood=False，缺失/跨平台保持默认 enable_ood=True，大队列（n_arm ≥ 20）启用 "
                "min_group_prop = 0.005。"
            ),
        ],
    ),
    (
        "讨论",
        [
            (
                "防御性开放集核算、比例自适应 S_insuff 救济与核心机制",
                "同模型 2×2 消融（图 1D–E）、四方法 S_insuff 验证（附图 S6；附表 S51–S56）与比例自适应 RNA 扫描（附表 S57）厘清了三项核心机制：第一，谱系缺失下供者和谐化"
                "多簇 OOD 细分（而非单箱 Unknown）将骨髓误差由 24.6% 压至 0.31%；第二，锚点重中心化将跨平台距离门控饱和压低 13 倍（对 RefPCA-Uncal 44 倍），下游效应呈队列依赖；"
                "第三，显式隔离 S_insuff 消除单臂泄露并在 openkit-sc v2.1.0 中借助 min_group_prop = 0.005 彻底破解大队列端到端 RNA 串漏悖论（6/6 架构真实缺失 CD14_Mono 不可辨识误归因"
                "全部清零至 0.0%，同时天然 E-MTAB-10026 FAR@10% 由 40.0% 降至 26.0%、内置封闭模式由 35.0% 降至 24.7%），且按队列规模区分小队列默认 0.0 与大队列（n_arm ≥ 20）0.005。"
            ),
            (
                "与封闭映射器、深度变分迁移及从头分层伪体的互补定位",
                "十套队列评测界定了清晰的生态位而非泛化通吃。在 >92% 高覆盖完整同平台参考下，封闭或单箱模型可持平或优于多簇开放集（BMMC 完整参考 SingleR 4.4% 对 OpenKit 7.5%，但缺失下 "
                "SingleR 崩溃至 29.6%；盲态 E-MTAB-10026 mgp=0.0 下 scAdam 1-Bin 32.7%、内置封闭/单箱模式 35.0%/34.3% 优于多簇 40.0%）。附表 S58 的从头 Harmony + Leiden 对比进一步证实"
                "方法互补性：经典分层伪体在状态内主导大队列前 10% 排序占优（17.7%），却因缺少组成对比在 FDR ≤ 0.05 下误报 75.9%–83.7% 并在缺失情景失效（45.4% BMMC Omit16）；将相同 "
                "Leiden 聚类接入 OpenKit 定理 2 引擎即刻恢复精确守恒与 0.50% BMMC Omit16 误差。OpenKit 因此定位于面向不完整、跨平台或单臂临床队列的快速纯 CPU 防御性核算层。"
            ),
            (
                "统计学假设、尚存边界与未来方向",
                "五项边界需坦诚说明：（1）线性细胞均值 CP10K 核算系精确加性守恒所必需，旨在补充而非替代负二项计数逐态 DE（DESeq2/edgeR/muscat），存在等细胞加权、极高表达细胞胞内单纯形闭合、"
                "跨态抵消及交互项归并特征；虽定理 2 严格推广至任意供者 WLS（附表 S58，守恒 ≤ 3.84 × 10⁻¹⁵，r = 0.979–1.000），但等权供者 OLS 防止高细胞数供者主导方差 [5, 6]；"
                "（2）高方差单臂状态隔离以名义 BH FDR ≤ 0.05 灵敏度换取零不可辨识误报（附图 S6C；附表 S56）；（3）极端组织差异下（如尸体髓核 GSE230809）列标准化与 k_ood ≤ 4 可能过度拒识或压缩；"
                "（4）单队列删组刀切法 95% CI 普遍跨零（表 2），须结合跨队列一致性与生物学决策审计评估；（5）小队列（n = 11–16）仅适于探索性筛查，n = 36–96 支持 FDR 发现。未来将扩展稳健协方差、"
                "分批次支持检测、自适应 k_ood 及与计数 GLM 工具的无缝衔接。"
            ),
        ],
    ),
    (
        "结论",
        [
            (
                None,
                "OpenKit（openkit-sc）提供了一套快速、纯 CPU 原生的防御性开放集三分解归因框架，在多供者单细胞差异表达中建立了显式可辨识边界——以比例自适应支持隔离单臂状态（S_insuff），"
                "并在图谱缺失与跨平台偏移下分离细胞组成偏移与协变量校正后的状态内转录调控。凭借多簇 OOD 细分、球面 OOD 门控、定理 1–2 精确守恒（兼容供者 WLS 与从头聚类）、Smyth EB 1× IUT "
                "及可切换封闭运行模式，OpenKit 为临床单细胞基因组学提供了可复现的核算层以互补分层伪体差异表达分析。"
            ),
        ],
    ),
    (
        "研究方法",
        [
            (
                "人类队列整理、参考体系与全转录组文库 CP10K 归一化",
                "全部 17 个公开人类单细胞数据集（9 套基准体系 / 10 套测序队列、1,279,832 质控细胞、340 名去重供者；表 1；40 行输入 SHA256 清单见附表 S45）均保留原始整数 UMI 矩阵"
                "[23, 36–39, 47–49, 57–64]，按全转录组总文库 L_i = Σ_{all g'} C_{i,g'} 计算全库 CP10K 与 ln(1 + CP10K) [65] 后筛选共享前 3,000 表达基因。"
            ),
            (
                "正交零 RNA 表面蛋白（ADT）参考真值定义",
                "在四套 CITE-seq 基准中（BMMC 134-ADT、GSE155673 纯 39-ADT、GSE164378 纯 54-ADT 与盲态 E-MTAB-10026 纯 192-ADT），推理阶段零 RNA 特征参与，严格区分纯抗体确定性门控"
                "（如 CanonicalGate）与基于多模态作者标签训练的跨中心抗体分类器（如 CrossSite，二者一致率 68.55%；补充说明 S5–S6）。"
            ),
            (
                "五头校准集成、球面 OOD 门控与多簇细分模式（transfer.py & pipeline.py）",
                "严格对应 openkit_sc 代码（表 5）：筛选 1,200 共享高变基因拟合 G1–G5 五头组盲集成与跨供者温度校准，采用列标准化球面余弦距离 d_cos 与锚点重中心化阈值 τ_query 执行联合 OOD 判定。"
                "默认 enable_ood=True 在 N_ood ≥ 100 时执行供者和谐化 [22] 多簇细分（≤ 15 PC、k_ood ≤ 4，零细胞删除）；openkit-sc v2.1.0 支持 enable_ood=False 封闭模式与 n_ood_clusters=1 单箱消融。"
            ),
            (
                "定理 1–2 精确三分解守恒、比例自适应支持、供者 WLS 与统计推断（inference.py）",
                "状态 k 进入 S_shared 当且仅当双臂均满足细胞权 ≥ 10.0、臂均值占比 ≥ min_group_prop（默认 0.0；大队列 n_arm ≥ 20 推荐 0.005）且 ≥ min(2, n_arm) 供者各贡献 ≥ 2.0 细胞。"
                "基于组盲锚点与公共分母 s_pool(g) = mean_d(e_d(g)) + 0.1 构建逐供者守恒矩阵，对任意满秩设计矩阵 X 与正对角供者权阵 W_don（默认 OLS W_don = I；可选 donor_weights WLS）"
                "施加共享投影 P_{X,W} = (X^T W_don X)^+ X^T W_don，确保 β̂_total ≡ β̂_shift + β̂_within + β̂_unident 达 IEEE-754 机器精度（OLS ≤ 1.24×10⁻¹⁴，WLS ≤ 3.84×10⁻¹⁵）。"
                "配对差值经 Smyth EB 调节 t [54] 与 Berger 双侧 1× IUT [55] 计算 p_dom 并直接输入 BH-FDR [66]，以并列安全风险–覆盖率（AURC）[67] 与零调用 FAR=N/A 规则评估。"
            ),
            (
                "已知注入压力测试、min_group_prop 扫描、从头 Leiden + WLS 审计与可复现归档",
                "20 重复已知注入测试（附表 S56）在真实 E-MTAB-10026 协变量与比例下保留 80% 未注入基因并注入 20% 1.45× 状态内变化。附表 S57 扫描 6 种 RNA 架构跨 min_group_prop ∈ "
                "{0.0, 0.002, 0.005, 0.01, 0.02} 在 E-MTAB-10026、Wilk 与 BMMC 的表现。附表 S58 对比供者 WLS（w_d ∈ {1, √N_d, N_d}）及组盲从头 PCA + Harmony + Leiden（res = 0.5/0.8）"
                "配合精确度加权逐簇 log2 伪体 Smyth EB（Stouffer meta-t / Cauchy omnibus）与 OpenKit 定理 2 引擎。全部 16 方法及 RTX 5090 GPU scPoli/scANVI/scAdam [29–32, 68, 69] 采用统一输入与"
                "刀切法 [70] 评估；代码与全部 58 张附表归档于 GitHub（https://github.com/babarose2023/openkit-sc）及 Zenodo（https://doi.org/10.5281/zenodo.24688734）。"
            ),
        ],
    ),
    (
        "附加文件",
        [
            (
                None,
                "附加文件 1（Additional_file_1_Supplementary_Information.pdf）：补充说明 S1–S7（含定理 1–2 及 WLS 守恒证明、五头集成与五随机种子消融、正交 ADT 门控、脊柱 IVDD 阴性边界、"
                "盲态 E-MTAB-10026 协议披露、S_insuff 四方法与 min_group_prop 救济及从头 Leiden/WLS 审计、附表 S1–S58 指南）及附图 S1–S6。"
            ),
            (
                None,
                "附加文件 2（Additional_file_2_Supplementary_Tables_S1_to_S58.xlsx）：无截断完整 Excel 工作簿，含 README_Index 与全部 58 张完整审计附表（S1–S58，含附表 S57 min_group_prop "
                "端到端 RNA 救济与附表 S58 供者 WLS 及从头 Harmony + Leiden 分层伪体对比）。"
            ),
        ],
    ),
    (
        "声明",
        [
            ("伦理审批与知情同意", "不适用。本研究仅对已公开发表并经原研究机构伦理审查与知情同意的去标识化人类单细胞转录组数据进行二次方法学分析。"),
            ("发表同意", "不适用。本稿件不包含任何可识别个人身份的信息。"),
            (
                "数据与代码可用性",
                "全部 17 个公开人类单细胞数据集均可通过 GEO、ArrayExpress/BioStudies 及 CZ CELLxGENE 公开获取（完整登录号与 SHA256 清单见附表 S45）。openkit-sc 软件包"
                "（MIT 协议；v2.0.0 冻结核心永久归档于 Zenodo，向后兼容 v2.1.0 托管于 GitHub）、全部 58 张审计附表、实测 BMMC 与充分统计量数据包、预锁定协议及独立 /tmp 验证脚本"
                "均公开归档于 https://github.com/babarose2023/openkit-sc 与 https://doi.org/10.5281/zenodo.24688734（概念 DOI：https://doi.org/10.5281/zenodo.24688733）。"
            ),
            ("利益冲突", "作者声明不存在任何利益冲突。"),
            ("经费资助", "本研究无外部科研经费资助。"),
            ("作者贡献", "张江提出研究构想、设计 OpenKit 统计方法、开发 openkit-sc 软件包、实施基准测试与验证分析、绘制图表并撰写初稿；董子涵参与队列整理、验证审计与稿件修订；李明参与临床队列阐释、方法学验证与稿件审校。全体作者均审阅并批准终稿。"),
            ("致谢", "感谢复旦大学附属华山医院骨科与深圳大学医学部提供的计算与科研支持，并衷心感谢公开共享人类单细胞与 CITE-seq 队列数据的各研究团队。"),
        ],
    ),
]

FIGURE_LEGENDS_ZH = [
    (
        "图 1. OpenKit 架构、S_insuff 隔离机制、三分解实证收益与同模型 2×2 消融。",
        "（A）四阶段 openkit-sc 流程（完整参数见表 5）：参考与查询输入、五头球面 OOD 门控、组盲供者和谐化多簇 OOD 细分与双臂支持划分（S_shared 对 S_insuff），以及协变量校正定理 2 三分解守恒（≤ 1.24×10⁻¹⁴）与 1× IUT 主导检验。"
        "（B）病例独有新发态 S3* 概念示意：强制两分解造成信号泄露，OpenKit 将其隔离于 β̂_unident 并干净弃权。"
        "（C）BMMC CaseOnly_EmergentState 配对两分解对三分解不可辨识误归因（5/7 架构下降，OpenKit 减半；附表 S1、S55）。"
        "（D）单线程锁定 BMMC 16 缺失同模型 2×2 消融（单箱 24.6% → 多簇 0.31%；附表 S43）。"
        "（E）Wilk Seq-Well 五随机种子锚点重中心化轨迹（距离 OOD 23.1%→1.8%，单箱 7.5%→4.9%，多簇 1.3%→2.9%；附表 S44）。"
    ),
    (
        "图 2. 人类骨髓（BMMC）跨外折谱系缺失、开放集路由与完整参考对比。",
        "（A）Fold A 未见供者（n = 4,515）在髓系与 B 谱系缺失下的 UMAP 与实时 OpenKit OOD 标注。"
        "（B）行归一化混淆矩阵：缺失 B*（79%）与 Myeloid*（67%）路由至 OOD 亚簇，Erythroid/HSPC/NK 保持 85%–93% 对角保真度。"
        "（C）跨外折 16 缺失情景 10 种参考锚定方法 FAR@10% 对比（OpenKit Fold A 1.5% 对比 SingleR 29.6%；附表 S4–S5）。"
        "（D）10%–50% 覆盖风险–覆盖率曲线。"
        "（E）完整参考（10 组合，零缺失）同尺度对比（SingleR 4.4%、scANVI OpenOOD 5.4% 略低于 OpenKit 7.5%，与面板 C 形成鲜明对照）。"
    ),
    (
        "图 3. 跨平台 OOD 门控对比、五项跨平台迁移审计、特异性富集与配对刀切法森林图。",
        "（A）Wilk Seq-Well 共享 UMAP 2×2 对比（RefPCA-Uncal 距离门控 73.5% 对 OpenKit 1.65%）。"
        "（B）五项跨平台迁移双指标（距离门控与联合 OOD）审计（附表 S6）。"
        "（C）Wilk 各谱系 OpenKit OOD 富集（全部 4 种未建模谱系居前四；附表 S7）。"
        "（D）Wilk（n = 13）与 GSE155673（n = 12）留一供者 ΔFAR 10%/20% 覆盖森林图（完整区间见表 2）。"
    ),
    (
        "图 4. 外部队列刀切法审计、正交 39-ADT 基准与 Liu 46 供者 COVID-19 归因。",
        "（A）三项回顾性外部队列（对称每块重跑）、纯 39-ADT 缺失及盲态 E-MTAB-10026（CanonicalGate 与 CrossSite；附图 S5–S6、附表 S57）配对 ΔAURC 95% CI 森林图。"
        "（B）GSE155673 纯 39-ADT 去标记基因基准（缺失情景 OpenKit 16.6% 对比无 CD41/CD235a 粗 8 门自然真值）。"
        "（C）Liu 46d 名义 BH FDR ≤ 0.05 经验 FAR 对召回帕累托前沿。"
        "（D）Liu 46d 归因象限图：确认 785 状态内基因，拦阻 226/328 PB 假阳性并 100% 排除 8/8 纯组成基因。"
    ),
    (
        "图 5. 九队列人类椎间盘退变临床压力测试（374,508 细胞，54 名供者）。",
        "（A）七手术发现队列髓核 UMAP（253,686 细胞，8 态）。"
        "（B）原始 PECAM1⁺ UMI 检出（尸体 GSE230809 0.03% 对手术 4.23%/5.23%）与封闭/开放内皮比例对比（88.1% → 8.2% → 1.15%；附表 S35）。"
        "（C）预锁定 GSE230809 阴性复制边界（ΔR 95% CI 跨零低于 +0.10；附表 S31）。"
        "（D）GSE230809 供者 10 年零重叠年龄断层与 ~Deg + Age 混杂不稳定性（804 → 449，0 FDR ≤ 0.05；附表 S36）。"
        "（E）GSE153066（~Deg + Age + Sex）前 6 个探索性蛋白编码候选基因（名义 p_dom = 0.015–0.020，全基因组 BH FDR = 1.00）。"
    ),
    (
        "图 6. 稀疏配对对照、九情景帕累托前沿、纯 CPU 扩展性与部署工作流。",
        "（A）跨化学配对疫苗对照（GSE164378 5' 54-ADT，85 真阳性）：顶部状态栏区隔零调用弃权方法（0 调用，FAR N/A）与下方 0% 基线，虚线示 71.7% 强取下界，PB 触发 44 调用（63.6% FAR；附表 S24）。"
        "（B）九情景平均 FAR@10% 对平均 AURC 帕累托前沿（表 3；附图 S1A、S2）。"
        "（C）拟合后纯 CPU 线性 O(N) 扩展（80k 细胞 4.69 s）与一次性参考拟合插图（表 4；附表 S41–S42）。"
        "（D）openkit_decompose_anndata 实用流程：高覆盖 >92% 选封闭模式（enable_ood=False），缺失/跨平台用开放模式（enable_ood=True），大队列（n_arm ≥ 20）启用 min_group_prop = 0.005。"
    ),
]
