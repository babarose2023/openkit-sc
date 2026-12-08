#!/usr/bin/env python3
"""
P2_OpenKit_v26_03b_content_zh.py
Complete, fluent academic Chinese full-text translation mirrored 1:1 to the
upgraded *Genome Biology* Method English manuscript (Table 1->5, Fig 1->6, synced Refs 1->86, S1->S61).
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd

from openkit_refs_registry import resolve_legends, resolve_sections, resolve_tables
from P2_OpenKit_v26_03a_content_en import CITATION_ORDER

_V17 = Path("/home/zhangjiang/storage/项目1传统生信/paper2_spine_atlas/results/v17_sprint_audit")


def _v25_sinsuff_paragraphs_zh() -> list[tuple[str | None, str]]:
    """Dynamically builds TSV-verified Chinese S_insuff validation + proportion-adaptive min_group_prop rescue paragraphs."""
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

    def s57_val(sc, gset, arch, mgp, col, cohort=None):
        sub = d57[
            (d57["Scenario"] == sc)
            & (d57["GeneSet"] == gset)
            & (d57["RNA_Architecture"] == arch)
            & (d57["min_group_prop"] == mgp)
        ]
        if cohort is not None:
            sub = sub[sub["Cohort"] == cohort]
        return float(sub.iloc[0][col])

    s_isg = ds[ds["Scenario"] == "EMTAB_Pure192ADT_CD169hi"]
    isg_2w = int((s_isg["2W_Forced_Call"] == "Within_Called").sum())
    isg_3w = int((s_isg["OpenKit_3Way_Call"] == "Within_Called").sum())
    bm_r = db.loc["OpenKit_RNA_EndToEnd"]
    bm_a = db.loc["Exact_134ADT_Labels"]

    liu_fdr0 = s57_val("Natural_AgeSexAdj", "AllExpressed", "OpenKit_Open", 0.0, "FAR_FDR05", "Liu_46d_5P_COVID") * 100
    liu_fdr5 = s57_val("Natural_AgeSexAdj", "AllExpressed", "OpenKit_Open", 0.005, "FAR_FDR05", "Liu_46d_5P_COVID") * 100
    liu_rec5 = s57_val("Natural_AgeSexAdj", "AllExpressed", "OpenKit_Open", 0.005, "PureWithin_FDR05", "Liu_46d_5P_COVID") * 100
    ra_far0 = s57_val("Natural_SexAgeBatchAdj", "AllExpressed", "OpenKit_Open", 0.0, "FAR10", "RA_36d_Autoimmune") * 100
    ra_far5 = s57_val("Natural_SexAgeBatchAdj", "AllExpressed", "OpenKit_Open", 0.005, "FAR10", "RA_36d_Autoimmune") * 100
    mm_aurc0 = s57_val("Matched_7Lineage_BMMC_Ref", "AllExpressed", "OpenKit_Open", 0.0, "AURC", "MARSseq_66d_Myeloma")
    mm_aurc5 = s57_val("Matched_7Lineage_BMMC_Ref", "AllExpressed", "OpenKit_Open", 0.005, "AURC", "MARSseq_66d_Myeloma")
    mm_rec5 = s57_val("Matched_7Lineage_BMMC_Ref", "AllExpressed", "OpenKit_Open", 0.005, "PureWithin_FDR05", "MARSseq_66d_Myeloma") * 100
    mm_rec10 = s57_val("Matched_7Lineage_BMMC_Ref", "AllExpressed", "OpenKit_Open", 0.01, "PureWithin_FDR05", "MARSseq_66d_Myeloma") * 100

    p1 = (
        "鉴于 12 态 E-MTAB-10026 面板不含单臂支持不足状态（S_insuff），我们专门实施了独立验证，将 OpenKit 三分解"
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
        "190/716 例 CD14_Mono 不可辨识误报。在主要单臂 CD14_Mono（N_Unident = 716）上，OpenKit 三分解在终点 1 上相对 2W_Shared2IUT 展现出决定性优势："
        f"将 20% 覆盖不可辨识误报由 23.3%（2W_Forced）、19.2%（2W_DropReNorm）及 14.3%（2W_Shared2IUT）彻底清零至 0.0%（相对 "
        f"2W_Shared2IUT {jci('Ctrl_Asym_CD14_Mono_0Hlt','2W_Shared2IUT','Delta_UnidFC20_pp','CI95_UnidFC20_Lo','CI95_UnidFC20_Hi')}，"
        "21/21 胜）并恢复精确总量守恒（对照 2W_Shared2IUT 最大误差 0.84；Indep_WTop20 为 40.3% 对 30.7% DropReNorm 与 44.9% "
        "Shared2IUT [−4.5 pp 无显著差异]）。正如单纯形稀释叠加 Y_d^unident 进入全组织 Berger IUT 所示，高方差单臂区室以全组织名义 BH "
        "FDR ≤ 0.05 灵敏度收缩换取零不可辨识误报（Plasmablast 71.0%/74.5% → 56.7%；RBC 77.0%/72.4% → 11.9%；CD14_Mono 37.2%/81.4% → 0.0%；"
        "临床 51 亚群 53.7%/51.9% → 35.6%；附图 S6C），而下游在 S_shared 上运行分层逐态 DE 仍保留完整谱系特异检出力。"
    )

    p3 = (
        "尤为关键的是，我们在纯抗体 CD14_Mono 敲除上的初始端到端 RNA 迁移检查（附表 S53）暴露了一项规模缩放规律：在 O(1) 绝对支持门槛"
        "（每臂 ≥ 10 细胞且 ≥ 2 供者；min_group_prop = 0.0）下，不可避免的跨谱系 RNA 误分率 ε ≈ 0.2% 会产生 O(ε·N_arm) 例误分细胞，"
        "当单臂细胞数达到 N_arm ≥ 5,000–10,000 时必然击穿 10 细胞门槛，致全部五种 RNA 架构均未触发 S_insuff（OpenKit 20% 不可辨识误报 "
        "= 18.5%，9 例 FDR ≤ 0.05 误报）。交叉核查揭示了两类机制（附表 S57）：首先，在仅按抗体阈值敲除时，健康臂仍被 RNA 判为 CD14_Mono 的 "
        "1,220 个细胞中 93.3%（1,138/1,220）系多模态真实 CD14 单核细胞（q_ctrl = 3.00%，因此 0.5% 门槛无法在此场景隔离 CD14_Mono，并使 "
        "PureADT_0Hlt 不可辨识误报由 18.5% 略升至 23.7%、FDR 误报由 9 升至 13）；其次，在移除全部多模态 CD14 单核细胞使健康臂仅剩纯 RNA 误分"
        f"（82/40,378 细胞，0.203%）后，这 82 个细胞仍在全部 6/6 架构下击穿 10 细胞门槛（OpenKit 不可辨识误报 = "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'Unident_FC_Cov20')*100:.1f}%、"
        f"FAR@10% = {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'FAR10')*100:.1f}%、"
        "3 例 FDR 误报；scAdam 1-Bin 达 28 例）。启用比例自适应支持参数 min_group_prop = 0.005（每臂均值占比 ≥ 0.5%，默认保持 0.0）后，"
        "该大队列串漏在全部 6/6 RNA 架构下迎刃而解：CD14_Mono 稳定触发 S_insuff，将 6/6 架构的 20% 不可辨识误报全部清零至 0.0%（OpenKit "
        "30.2% → 0.0%）、FDR 不可辨识误报全部清零（OpenKit 3 → 0 且保留 257 次总调用；scAdam 1-Bin 28 → 0 且总调用由 336 缩至 9），将 OpenKit FAR@10% 由 82.7% 压降至 "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}%"
        f"（AURC {s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'AURC'):.4f} → "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'AURC'):.4f}），并将 PureWithin_WTop20 由 "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.0,'PureWithin_WTop20')*100:.1f}% 跃升至 "
        f"{s57_val('Ctrl_Asym_CD14_Mono_TrueAbsent_0Hlt','AllExpressed','OpenKit_Open',0.005,'PureWithin_WTop20')*100:.1f}%（守恒误差 "
        "9.58 × 10⁻¹⁶；全组织 PureWithin_FDR05 如预期由 36.1% 收缩至 0.0%）。在未删减天然 E-MTAB-10026 上开展的探索性事后敏感性分析（附表 S57；与独立重拟合的附表 S60 相差 0.3–0.7 pp）"
        "进一步显示：健康供者仅含 0.14% RNA 分配的浆母细胞（59 vs 3,376 COVID 细胞，14.9×；对照 192-ADT 蛋白真值健康 0.374% / 6.13×，附表 S49）"
        "及 0.18% OOD_4；设置 min_group_prop = 0.005 后全部 6/6 架构同步改善——OpenKit 开放集模式 FAR@10% 由 40.0% 降至 "
        f"{s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}%（CanonicalGate；FDR FAR 48.4% → "
        f"{s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'FAR_FDR05')*100:.1f}%；PureWithin_FDR05 49.6% → "
        f"{s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Open',0.005,'PureWithin_FDR05')*100:.1f}%；去标记基因 46.5% → "
        f"{s57_val('Natural_96d_CanGate','MarkerExcluded','OpenKit_Open',0.005,'FAR10')*100:.1f}%）及由 43.0% 降至 "
        f"{s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'FAR10')*100:.1f}%（CrossSite；FDR FAR 51.5% → "
        f"{s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'FAR_FDR05')*100:.1f}%；PureWithin_FDR05 64.6% → "
        f"{s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Open',0.005,'PureWithin_FDR05')*100:.1f}%），内置封闭模式达 "
        f"{s57_val('Natural_96d_CanGate','AllExpressed','OpenKit_Closed',0.005,'FAR10')*100:.1f}% / "
        f"{s57_val('Natural_96d_CrossSite','AllExpressed','OpenKit_Closed',0.005,'FAR10')*100:.1f}%（清除 51 例非免疫球蛋白假阳性，"
        "PureWithin_WTop20 提升 +7.2 至 +8.3 pp）。尤为重要的是，在三项完全独立的回顾性大队列上开展的特异性验证（附表 S57）证实了 "
        f"min_group_prop = 0.005 的安全性：Liu 46d FDR FAR 由 {liu_fdr0:.1f}% 降至 {liu_fdr5:.1f}% 且召回维持 {liu_rec5:.1f}% 不变，"
        f"RA 36d FAR@10% 由 {ra_far0:.1f}% 改善至 {ra_far5:.1f}%，MARS-seq 66d 维持 0.0% FAR 与稳定 AURC（{mm_aurc0:.4f} → "
        f"{mm_aurc5:.4f}，召回 {mm_rec5:.1f}%；而若过于激进设为 0.01 则误隔离 OOD_4 致召回跌至 {mm_rec10:.1f}%），且 BMMC 完全不变"
        "（Omit16 0.31%，Emerg4 7.04%）。相反，小样本 Wilk 13 供者（n_ctrl = 6；单线程基线 3.3%）在 0.005 下"
        "过度隔离共享浆母细胞（3.3% → 18.7%；0.002 下不变），从而确立了原则性规则：小队列（n_arm < 20）维持默认 0.0，大队列"
        "（n_arm ≥ 20 / N_arm ≥ 20,000 细胞）启用 0.005。"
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
    "在多供者单细胞 RNA 测序中，面对未建模谱系、跨平台偏移或单臂细胞状态，准确分离细胞组成变化与固有转录调控往往告败。我们提出开放集三分解核算框架 OpenKit，整合球面分布外多簇细分、比例自适应单臂隔离、协变量精确守恒以及面向分层计数差异表达的一阶段守恒门控（OpenKit-Gated Two-Stage）。在非循环负二项计数基准中，门控 OpenKit 在泛谱系缺失中将陷阱假阳性压至 0.00%（FDP 2.5%–11.4%，召回 81%–92%；官方计数流程 FDP 达 45%–64%），并在单谱系差异表达情景以 0.24% 陷阱误报救回灵敏度（42% 对 0%）。跨 1,279,832 个细胞（340 名供者），OpenKit 在六大独立队列等权榜位居第一（0.3474 AURC），在 E-MTAB-10026 上 7/7 召回单核 ISG，并在零删除骨髓瘤队列中自然隔离单臂区室。"
)

_RAW_TABLES_ZH = {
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
            ["RA 自免外周血（CELLxGENE）*", "回顾性外部验证 3（预锁定）", "10x 3' v3 多批次", "108,717", "36", "作者 PBMC 归因 + 单核/B缺失", "~RA+Sex+Age+Batch"],
            ["疫苗纵向 5' 54-ADT（GSE164378）§", "跨化学稀疏对照", "10x 5' + 54-ADT", "49,147", "8（×2时点）§", "纯54-ADT零RNA（85真阳性）", "~Day2 + Donor"],
            ["Stephenson 192-ADT（E-MTAB-10026）†", "盲态外部验证（时间戳锁定）", "10x 5' + 192-ADT", "214,362", "96", "192-ADT CanGate 与 CrossSite + S_insuff", "~COVID+Site+Sex+Age_z"],
            ["人类脊柱 IVDD 图谱（9队列）‖", "临床压力测试", "10x 3' scRNA-seq", "374,508", "54", "预锁定 GSE230809 + GSE153066", "~Deg+Age(+Sex)"],
            ["全部审计数据总计", "9 套体系 / 10 套队列", "4 种 scRNA 平台", "1,279,832", "340§", "4纯ADT + 3回顾外部 + 脊柱临床", "命题2精确守恒"],
        ],
        "footnote": "§供者去重说明：第 1 行与第 8 行均源自 Hao 等 GSE164378 [@Hao2021] 的同一批 8 名志愿者（P1–P8，第 8 行为 2 时点配对采样），扣除重叠后精确为 340 名去重供者（跨越 17 个公开数据集构成的 9 套人类基准体系 / 10 套测序队列）。*标记为预锁定回顾性外部验证队列（第 7 行：Binvignat 等，CZ CELLxGENE Collection e1a9ca56-f2ee-435d-980a-4f49ab7a952b；Age 为 CELLxGENE development_stage 供者年龄）。†标记为建模前时间戳锁定的盲态外部验证队列（盲态协议 SHA256 = ffca4b46...，实际执行的四方法 S_insuff 验证协议 SHA256 = cda42293...；GSE228597 因 100% 病例–批次共线性已于建模前排除）；并列报告 CrossSite 与 CanonicalGate 两套零 RNA 蛋白真值（细胞一致率 68.55%，补充说明 S5）。‖脊柱 IVDD 包含 7 队列多解剖区室人类椎间盘发现图谱（253,686 细胞，27 供者：183,344 NP、33,366 AF、36,976 CEP，整合手术 NP 与尸体/器官供者 NP/AF/CEP 及 Modic CEP：GSE165722、GSE251686、GSE199866、GSE205535、GSE255768、GSE160756、GSE244889）、外部手术 NP（GSE153066）及外部尸体 NP（GSE230809）。全部输入 SHA256 清单见附表 S45。"
    },
    "Table_2": {
        "title": "表 2. 预设 10% 与 20% 覆盖率下配对供者 / 删组刀切法 95% 置信区间对比（负值表示 OpenKit 更优；除固定上游预测行§外均为每块对称重跑）。",
        "headers": ["验证队列 / 情景（重抽样设计）", "对比基线方法", "ΔFAR@10%（95% CI，pp）", "ΔFAR@20%（95% CI，pp）", "ΔAURC（95% CI）", "胜出子集（AURC）"],
        "rows": [
            ["Wilk Seq-Well 13d（留一供者）", "Harmony 3-Way", "−6.00 [−35.67, +23.67]", "−8.00 [−59.50, +43.50]", "−0.0464 [−0.3060, +0.2132]", "12/13"],
            ["Wilk Seq-Well 13d（留一供者）", "Scanpy 3-Way§", "−7.67 [−30.16, +14.82]", "−8.16 [−54.94, +38.62]", "−0.0548 [−0.2793, +0.1697]", "12/13"],
            ["Wilk Seq-Well 13d（留一供者）", "SingleR 3-Way§", "+2.66 [−4.95, +10.27]", "+3.67 [−13.55, +20.89]", "+0.0112 [−0.0760, +0.0984]", "5/13"],
            ["Wilk Seq-Well 13d（留一供者）", "CellTypist 3-Way", "+3.00 [−9.06, +15.06]", "+6.00 [−34.31, +46.31]", "+0.0123 [−0.1878, +0.2124]", "6/13"],
            ["Wilk Seq-Well 13d（留一供者）", "全队列伪体 PB", "−48.67 [−127.01, +29.67]", "−39.83 [−119.75, +40.09]", "−0.2568 [−0.7688, +0.2552]", "13/13"],
            ["GSE155673 12d（留一供者）", "Harmony 3-Way", "−16.33 [−111.54, +78.88]", "−15.16 [−98.15, +67.83]", "−0.1165 [−0.6258, +0.3928]", "9/12"],
            ["GSE155673 12d（留一供者）", "SingleR 3-Way§", "−11.00 [−77.63, +55.63]", "−15.00 [−80.28, +50.28]", "−0.1153 [−0.5064, +0.2758]", "12/12"],
            ["GSE155673 12d（留一供者）", "CellTypist 3-Way", "−15.33 [−90.25, +59.59]", "−17.66 [−80.14, +44.82]", "−0.1234 [−0.4880, +0.2412]", "12/12"],
            ["MARS-seq 66d*（22×3供者块）", "Harmony 3-Way", "0.00 [0.00, 0.00]", "0.00 [0.00, 0.00]", "−0.0022 [−0.0604, +0.0560]", "13/22"],
            ["MARS-seq 66d*（22×3供者块）", "SingleR 3-Way§", "0.00 [0.00, 0.00]", "0.00 [0.00, 0.00]", "−0.0029 [−0.0529, +0.0471]", "15/22"],
            ["MARS-seq 66d*（22×3供者块）", "CellTypist 3-Way†", "0.00 [0.00, 0.00]", "0.00 [0.00, 0.00]", "+0.0027 [−0.0439, +0.0493]", "0/22"],
            ["Liu COVID 46d*（23×2供者块）", "Harmony 3-Way", "+0.33 [−3.08, +3.74]", "−0.66 [−6.39, +5.07]", "−0.0008 [−0.0216, +0.0200]", "18/23"],
            ["Liu COVID 46d*（23×2供者块）", "SingleR 3-Way§", "+1.00 [−3.73, +5.73]", "+0.34 [−6.07, +6.75]", "+0.0053 [−0.0117, +0.0223]", "0/23"],
            ["Liu COVID 46d*（23×2供者块）", "CellTypist 3-Way†", "+0.33 [−3.66, +4.32]", "+1.34 [−5.32, +8.00]", "+0.0103 [−0.0076, +0.0282]", "0/23"],
            ["RA 外周血 36d*（18×2供者块）", "Harmony 3-Way", "−0.33 [−20.87, +20.21]", "−3.50 [−15.65, +8.65]", "−0.0087 [−0.0443, +0.0269]", "17/18"],
            ["RA 外周血 36d*（18×2供者块）", "SingleR 3-Way§", "+0.67 [−10.50, +11.84]", "−2.83 [−13.06, +7.40]", "−0.0034 [−0.0253, +0.0185]", "17/18"],
            ["RA 外周血 36d*（18×2供者块）", "CellTypist 3-Way†", "0.00 [−19.71, +19.71]", "−3.83 [−14.70, +7.04]", "−0.0074 [−0.0388, +0.0240]", "17/18"],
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
        "footnote": "报告统一单线程（1/1/1/1）下未截断正态近似刀切法 95% 置信区间（对应附表 S10、S13、S27、S37–S39、S47）。*三项预锁定回顾性外部队列；†OpenKit、Harmony 与官方 CellTypist 1.7.1（majority_voting=True）在每个块内从零重跑。‡盲态 E-MTAB-10026 在默认 min_group_prop = 0.0 下报告（探索性事后 0.005 敏感性见附表 S57），“OpenKit（单箱模式）”指同一 openkit-sc 包内置的 n_ood_clusters = 1 消融模式。§单细胞独立映射器（官方 BiocPy SingleR 0.5.0、Scanpy）与 GPU 基线（scANVI/scPoli/scAdam）切分全队列上游预测后逐块重算命题 2。"
    },
    "Table_3": {
        "title": "表 3. 16 种统一单线程官方口径方法在九大高信号基准情景上的零缺失总榜（含官方 BiocPy SingleR 0.5.0 与 CellTypist 1.7.1；按九情景平均 FAR@10% 升序排列）。",
        "headers": ["方法名称", "架构类型", "均 FAR@10%", "均 FAR@20%", "均 AURC", "BMMC 缺失16", "BMMC 匹配10", "Wilk 微孔", "GSE155673", "Liu 46d AURC", "RA 自然 AURC"],
        "rows": [
            ["OpenKit", "开放三分解 CPU", "12.48%", "21.16%", "0.3934", "0.31%", "5.07%", "3.33%", "14.00%", "0.2836", "0.5644"],
            ["Soft-kMeans-Nbhd", "无参考软k均值", "13.02%", "21.10%", "0.3919", "0.33%", "7.53%", "4.00%", "17.00%", "0.2879", "0.5924"],
            ["scANVI OpenOOD", "GPU 深度开放", "13.06%", "22.46%", "0.4016", "2.90%", "5.43%", "3.00%", "8.33%", "0.2775", "0.5756"],
            ["scANVI 1-Bin", "GPU 深度单箱", "14.09%", "23.33%", "0.4076", "7.46%", "5.43%", "3.67%", "11.33%", "0.2787", "0.5760"],
            ["scPoli Closed", "GPU 深度封闭", "14.59%", "24.28%", "0.4157", "5.29%", "7.60%", "1.00%", "20.00%", "0.2763", "0.5712"],
            ["scPoli 1-Bin", "GPU 深度单箱", "15.14%", "24.37%", "0.4209", "6.62%", "8.13%", "19.67%", "8.33%", "0.2769", "0.5709"],
            ["scPoli OpenOOD", "GPU 深度开放", "15.79%", "25.38%", "0.4235", "3.63%", "7.47%", "5.33%", "31.33%", "0.2844", "0.5724"],
            ["Simple 1-Bin", "单箱未知态", "15.87%", "25.13%", "0.4228", "24.60%", "5.43%", "4.33%", "11.33%", "0.2746", "0.5714"],
            ["SingleR 3-Way", "官方 BiocPy", "15.95%", "25.92%", "0.4251", "1.56%", "11.00%", "0.67%", "25.00%", "0.2783", "0.5678"],
            ["Harmony 3-Way", "封闭三分解", "17.10%", "26.71%", "0.4283", "2.21%", "8.20%", "9.33%", "30.33%", "0.2844", "0.5731"],
            ["Hard LogReg", "封闭三分解", "17.90%", "27.72%", "0.4355", "13.35%", "9.00%", "2.67%", "31.00%", "0.2731", "0.5729"],
            ["CellTypist 3-Way", "官方多数投票", "18.15%", "27.37%", "0.4344", "17.23%", "11.50%", "0.33%", "29.33%", "0.2733", "0.5718"],
            ["scANVI Closed", "GPU 深度封闭", "18.91%", "28.24%", "0.4370", "14.46%", "8.77%", "3.00%", "37.33%", "0.2749", "0.5746"],
            ["Scanpy 3-Way", "封闭三分解", "19.19%", "28.43%", "0.4381", "9.83%", "12.03%", "11.00%", "30.00%", "0.2735", "0.5765"],
            ["RefPCA-Uncal", "未校准 Ref-PCA", "20.62%", "28.38%", "0.4321", "11.54%", "9.60%", "8.33%", "9.67%", "0.3027", "0.6335"],
            ["全队列伪体 PB", "总表达差异基线", "39.47%", "46.41%", "0.5637", "68.62%", "68.57%", "52.00%", "49.33%", "0.2876", "0.5790"],
        ],
        "footnote": "加粗数值仅标示各数值列中的最优（最低）得分。全部 10 种 CPU 方法在统一锁定的单线程 BLAS 环境（1/1/1/1）下采用官方 BiocPy singler 0.5.0（SingleR 3-Way）与官方 celltypist 1.7.1 majority_voting=True（CellTypist 3-Way）；Soft-kMeans-Nbhd 为 24 簇无参考软 k 均值邻域基线（非 miloDE）。均值覆盖跨 6 个独立队列（480,051 细胞）的 9 项高信号情景（完整 16×10 矩阵见附表 S32–S34 与附图 S1A、S2）；稀疏信号 GSE164378 单独报告于图 6A 与附表 S24。"
    },
    "Table_4": {
        "title": "表 4. 纯 CPU 运行耗时拆分（一次性参考拟合 vs 拟合后查询扩展）、命题 2 守恒误差与工程部署指南。",
        "headers": ["基准环节 / 运行阶段", "规模与设计矩阵", "耗时 / 守恒误差", "部署建议与适用边界"],
        "rows": [
            ["一次性参考模型拟合", "10,000 Liu / 15,916 Hao PBMC", "9.36 s / 14.95 s（每参考一次）", "跨任意多套查询队列无限复用（附表 S42）"],
            ["拟合后查询扩展（5k → 80k）", "3k 基因，46d（~COVID+Age+Sex）", "0.352 s → 4.693 s（β 误差 ≤ 1.55×10⁻¹⁵）", "线性 O(N) 纯 CPU 扩展（0.59 s / 万细胞；附表 S41）"],
            ["盲态 96 供者端到端", "214,362 PBMCs（~COVID+Site+Sex+Age_z）", "32.6 s 开放 / 22.5 s 封闭（单线程 CPU）", "较 GPU scANVI 快 4.4×，较官方 CellTypist 快 8.5×，较 scPoli 快 52.6×"],
            ["配对纵向守恒控制", "49.1k 细胞，8×2（~Day2+Donor）", "β 误差 1.85×10⁻¹⁵；0 例 FDR≤0.10", "稀疏信号（85 TP）：采用 FDR 弃权而非强取前 10%"],
            ["脊柱 IVDD 协变量守恒", "GSE230809（~Deg+Age）/ GSE153066（+Sex）", "β 误差 6.99×10⁻¹⁵ / 1.24×10⁻¹⁴", "核查协变量重叠度；n ≤ 16 时遵循 FDR 弃权"],
            ["谱系缺失 / 跨平台迁移", "BMMC、Seq-Well、MARS-seq、RA", "enable_ood=True（默认）；距离 OOD ≤1.65%", "核心防御场景；骨髓缺失误差较 SingleR 降 5×、较 CellTypist 降 55×"],
            ["大队列不对称支持（n_arm ≥ 20）", "E-MTAB、Liu、RA、MARS-seq", "min_group_prop=0.005（误差 ≤ 1.33×10⁻¹⁵）", "零假设置换 0.00% FDR（附表 S3）；清零真实缺失 CD14 串漏（30.2%→0.0%；附表 S57）"],
            ["高覆盖参考（>92%）/ 无图谱", "BMMC 匹配、E-MTAB / 从头 Leiden", "enable_ood=False（35.0%；事后 0.005 达 24.7%/31.7%）/ 0.50% BMMC", "高覆盖切封闭模式；下游在 S_shared 上衔接 edgeR/DESeq2（附表 S58、S61）"],
        ],
        "footnote": "全部纯 CPU 耗时无 GPU 加速（附表 S41–S42、S45–S46、S60）。全部基准基于统一 openkit-sc v2.3.0 软件包（核心 SHA256 = 0cd3c096...；归档于 https://github.com/babarose2023/openkit-sc 及 Zenodo 概念 DOI https://doi.org/10.5281/zenodo.24688733）。"
    },
    "Table_5": {
        "title": "表 5. openkit-sc 实现规范与基准评估规则明细。",
        "headers": ["模块 / 协议层级", "代码位置", "精确参数与实现规范", "验证与边界说明"],
        "rows": [
            ["五头校准集成（G1–G5）", "transfer.py:87–245", "G1 未中心化行 L2 余弦；G2 数据集内列 z-score（[−8,8]）行 L2 余弦；G3/G4 球面 PCA（≤40 PC）LogReg（C=2.0）与 MLP（64,32）；G5 参考标准化 PCA LogReg（C=0.5，≤15k 均衡细胞）；transfer.py:209 在投影参考 SVD 后对查询端 40 PC 再次列标准化以对齐跨平台主成分尺度", "min(n_ref_d, 4) 供者折校准温度 T_g；w_ref = clip((agree−0.55)/0.30, 0, 1)×0.20；偏斜单组织队列提示潜在角度偏移"],
            ["球面 OOD 门控", "transfer.py:235–364", "d_cos = 0.5(1−cos_PCA) + 0.5(1−cos_G2)；MAD_ref = max(1.4826·median|d_cos−m_ref|, 10⁻³)；跨供者 98% 分位 q_ref；z_ref = max((q_ref−m_ref)/MAD_ref, 2.0)", "高置信锚点 A={max p_ens ≥ 0.70}，pipeline/CLI 暴露 enable_anchor_recenter 开关（默认 True），|A|≥200 重中心化 τ_query；联合 OOD：d_cos>τ_query 或 max p_ens<0.55"],
            ["OOD 细分与运行模式", "pipeline.py:28–255", "enable_ood=True（默认）：N_ood ≥ 100 触发（≤800 基因，≤15 PC，供者 Harmony 8 轮，nc ≤ 4）；enable_ood=False 为封闭模式（K_open = K_ref）", "零细胞删除；高覆盖 >92% 参考切换 enable_ood=False（图 6D）"],
            ["双臂支持与供者加权", "inference.py:320–515", "S_shared 要求双臂细胞权 ≥ 10.0、臂均值占比 ≥ min_group_prop（默认 0.0；大队列 n_arm ≥ 20 / N_arm ≥ 20k 推荐 0.005）且 ≥ min(2, n_arm) 供者各 ≥ 2.0 细胞；可选正供者权重 donor_weights（WLS）", "OLS 守恒误差 ≤ 1.24×10⁻¹⁴，WLS 守恒误差 ≤ 3.84×10⁻¹⁵（命题 1–2；附表 S58）"],
            ["1× 主导 IUT 检验", "inference.py:515–555", "1× 严格幅值主导 |β_within| > max(|β_shift|, |β_unident|)（配对差值 Y_wi ± Y_sh 与 Y_wi ± Y_unid）；Smyth 先验自由度 d_0 ∈ [0.1, 100]", "活跃基因 Smyth EB 调节 t；p_dom,within = clip(2·min(p_w,pos, p_w,neg), 0, 1) 直接输入 BH-FDR"],
            ["基准真值标注器", "inference.py:757–772", "评估边界（mag_thresh = 0.15）：1.5× 判定 Comp/Within，1.25× 判定 Unident，全 <0.075 为 Null", "辅以非循环负二项计数真值基准（附表 S59）与独立分层 OLS Indep_WTop20（附图 S6）交叉验证"],
            ["并列安全风险–覆盖率", "inference.py:814–905", "稳定归并降序排序，并列块取确切块均值，40 网格梯形积分 AURC（5%–100%）", "名义 BH FDR 零调用（N_Called = 0）时返回 NaN 并标 N/A（绝不绘于 0%）"],
            ["验证与归档范围", "附表 S45；GitHub/Zenodo", "全部 CPU 基准统一单线程 BLAS 1/1/1/1（BMMC Fold A 逐比特复现 max|diff|=0.0）；核心组合 SHA256 = 0cd3c096...", "全部 11/11 单元测试与 8 项独立验证脚本通过（附表 S1–S62）"],
        ],
        "footnote": "统一 openkit-sc v2.3.0 核心组合 SHA256 = 0cd3c0966910cbac99fdca6bfd67d40f4c0805dafab944e07fe8ad0bb24e45b8，公开归档于 GitHub（https://github.com/babarose2023/openkit-sc）及 Zenodo（概念 DOI：https://doi.org/10.5281/zenodo.24688733）。"
    },
}

_RAW_SECTIONS_ZH = [
    (
        "背景介绍",
        [
            (
                None,
                "多供者单细胞 RNA 测序（scRNA-seq）已在人类疾病队列中广泛用于病例–对照转录组分析 [@Stuart2019Rev, Lahnemann2020, Heumos2023, Rood2022]，"
                "但几乎每项队列研究都面临一项根本性的归因难题：当某个基因在全组织水平呈现组间丰度变化时，它究竟源于细胞状态内部固有的转录调控、细胞类型比例漂移引发的组成混杂，"
                "还是来自仅在单一实验臂中具备充分供者支持的不可辨识状态贡献 [@muscat2020, Squair2021, Zimmerman2021, Murphy2022]？供者水平伪体差异表达与矩方法框架"
                "——包括 DESeq2、edgeR、limma-voom、muscat、dreamlet 与 Memento——虽可抑制细胞级伪重复 [@muscat2020, DESeq2_2014, edgeR2010, voom2014, limma2015, "
                "dreamlet2026, Memento2024, Lun2017]，但未分层的全队列伪体（Whole-cohort PB）对比仍混杂组成与调控 [@Squair2021, Soneson2018]。相反，差异丰度与细胞扰动工具"
                "（scCODA、Milo、CNA、DAseq、MELD、sccomp、DCATS 与 scDist）[@scCODA2021, Milo2022, CNA2022, DAseq2021, MELD2021, sccomp2023, DCATS2023, scDist2024]"
                "及无聚类邻域/潜空间差异表达框架（miloDE、LEMUR 与 MrVI）[@miloDE2024, LEMUR2025, MrVI2025] 虽各具优势，却均无法在任意临床协变量下对具名生物学状态给出"
                "代数精确守恒的供者级总量分解恒等式。"
            ),
            (
                None,
                "在常规参考锚定流程中，研究者借助 Seurat、Harmony、Scanpy ingest、SingleR、CellTypist、Symphony、Azimuth/Seurat v5、scArches、scANVI、scPoli、"
                "CellHint、scTab、集成共识注释器 PopV，或开放集分布外（OOD）神经网络分类器 CellMemory 与 scAdam（scParadise）[@Seurat3_2019, Harmony2019, Hao2021, "
                "Scanpy2018, SingleR2019, CellTypist2022, Symphony2021, Seurat5_2024, scArches2022, scANVI2021, scPoli2023, CellHint2023, scTab2024, PopV2024, "
                "CellMemory2025, scAdam2026] 以及单细胞基础模型 Geneformer、scGPT 与 SCimilarity [@Geneformer2023, scGPT2024, SCimilarity2025] 迁移标签"
                "（近期独立基准证实轻量级线性基线在零样本迁移上仍可匹敌甚至优于基础模型 [@Boiarsky2024, Kedzierska2025]）。然而临床病变组织频繁打破封闭世界假设 "
                "[@Abdelaal2019, Michielsen2023, Lotfollahi2024]，常浸润健康图谱缺失的粒细胞、血小板、红细胞、恶性浆细胞或病理新发状态 [@Wilk2020, Arunachalam2020, "
                "Ledergor2018, Gan2021, SchulteSchrepping2020]。强制封闭映射会将这些细胞强行吸收进邻近建模状态，制造伪状态内差异表达；而 PopV、CellMemory 与 scAdam 等"
                "止步于细胞级注释，并未解决不对称供者支持下的基因归因问题。三项结构障碍长期制约开放集归因：（1）经典两分解 Kitagawa–Oaxaca–Blinder 恒等式 "
                "[@Kitagawa1955, Oaxaca1973, Blinder1973] 会将缺乏双臂支持的单臂状态泄露进组成或状态内项；（2）将拒识细胞合并进单一“Unknown”箱会重建箱内组成混杂；"
                "（3）跨测序平台偏移（10x 3' 迁移至 Seq-Well、MARS-seq、10x 5' 或多批次临床外周血）会扭曲参考 PCA 欧氏距离并饱和距离门控 [@Mereu2020, Luecken2022, Tran2020]。"
                "此外，年龄、性别、批次与配对混杂会破坏事后校正的守恒性 [@Gan2021, Liu2021, Cherif2022, Stephenson2021]，仅依赖 RNA 标签评估归因亦存在双重使用循环性风险 "
                "[@Neufeld2024, PseudotimeDE2021]。"
            ),
            (
                None,
                "本文提出 OpenKit（Python 包 openkit-sc），一套专为不完整参考图谱、跨平台迁移与不对称供者支持临床队列打造的防御性开放集三分解线性 CP10K 核算框架——"
                "旨在避免灾难性误归因与不可辨识泄露，与基于计数的分层逐态伪体差异表达流程形成互补，而非在完整同平台图谱上替代封闭映射器。OpenKit 融合全转录组文库 CP10K 归一化、"
                "带比例自适应支持（min_group_prop）的单臂状态显式隔离（S_insuff）、数据集内标准化球面余弦 OOD 门控五头集成 [@Hendrycks2017, Sun2022]、组盲供者和谐化多簇 OOD 细分"
                "（零细胞删除），以及协变量校正后的精确三分解守恒恒等式（命题 1–2）和 Smyth 经验贝叶斯调节 t 检验 [@Smyth2004] 与 Berger 双侧 1× 交并主导检验（IUT）[@Berger1982]。"
                "我们首先在非循环 Gamma–Poisson 负二项（NB）计数真值基准上直面官方 PyDESeq2、edgeR QL、limma、BiocPy SingleR 与 CellTypist（附表 S59），继而在统一单线程 BLAS（1/1/1/1）口径下，"
                "跨 17 个公开数据集（包括 4 套正交 CITE-seq [@Stoeckius2017] 表面蛋白队列，组织为 9 套人类基准体系 / 10 套测序队列、340 名去重供者、1,279,832 个质控细胞）将 OpenKit 与 15 种统一口径 CPU/GPU 方法"
                "（其中 14 种状态锚定基线共享 OpenKit 命题 2 后端以隔离上游迁移保真度，全队列伪体 PB 作为未分层全组织上界）、scAdam [@scAdam2026]、两阶段 OpenKit→edgeR 逐态 DE、"
                "无监督从头 Harmony + Leiden 配合细胞数加权逐簇 log2(CP10K+1) 经验贝叶斯（StratLog2EB）或命题 2、供者加权最小二乘（WLS）及匹配可弃权两分解基线全面对比"
                "（表 1；附加文件 1：补充说明 S1–S7 与附图 S1–S6；附加文件 2：附表 S1–S62）。"
            ),
        ],
    ),
    (
        "研究结果",
        [
            (
                "开放集三分解架构、S_insuff 隔离与同模型消融",
                "OpenKit 以四阶段纯 CPU 流程接收无疾病标签的参考图谱与携带任意协变量设计矩阵 X = [1, cond, Z] 的多供者查询队列（图 1A；完整参数规范见研究方法与表 5）。"
                "阶段 1 基于全转录组总 UMI 计算全库 CP10K 并筛选 1,200 个共享高变基因；阶段 2 通过五头供者交叉验证校准集成（G1–G5；数据集内标准化余弦与球面 PCA 头 G1–G4 保持跨平台角度几何，"
                "一致性加权参考 PCA 头 G5 保留同平台幅度保真）与高置信锚点重中心化球面余弦距离 d_cos（默认 enable_anchor_recenter = True 以防范严重跨平台距离泛滥，可按需关闭；联合门控 "
                "d_cos > τ_query 或 max p_ens < 0.55）识别分布外细胞；阶段 3 在 N_ood ≥ 100 时执行组盲供者和谐化多簇 OOD 细分（k_ood ≤ 4 以避免在小队列中过度切分供者支持，零细胞删除；"
                "高覆盖参考可通过 enable_ood = False 切入内置封闭模式），并将全部状态划分为双臂充分支持集 S_shared（满足细胞数、供者数及可选 min_group_prop 门槛）与 S_insuff；"
                "阶段 4 通过共享线性投影实现供者级与系数级精确三分解守恒 β̂_total(g) ≡ β̂_shift(g) + β̂_within(g) + β̂_unident(g; S_insuff)（误差 ≤ 1.24 × 10⁻¹⁴；附图 S1B），"
                "并配合 Smyth EB 调节 t [@Smyth2004] 与 Berger 1× IUT 主导检验 [@Berger1982]。"
            ),
            (
                None,
                "图 1B 阐释了隔离 S_insuff 的必要性：当新发病理态 S3* 仅出现在病例组时，经典两分解会将其特异标志物（+2.0）泄露至组成或状态内项，而 OpenKit 将其隔离于 "
                "β̂_unident 内并清晰弃权。在骨髓 BMMC CITE-seq（GSE194122；90,261 细胞，9 供者，134-ADT 真值）[@LueckenBMMC2021] 的 CaseOnly_EmergentState（4 项缺失组合）上，"
                "将两分解升级为匹配三分解在统一单线程官方基线下仅在两套开放集架构中压降 20% 覆盖不可辨识误归因——将 OpenKit 降低 2.29 倍（16.1% → 7.0%；四方法审计 13.6% → 6.8%；附表 S1、S55）并将 "
                "Simple 1-Bin 由 17.7% 降至 12.4%——而全部五种封闭映射器（Harmony 16.8%→16.8%、Scanpy 15.5%→15.6%、Hard LogReg 17.0%→17.0%、官方 BiocPy SingleR 17.1%→17.1%、官方 CellTypist 17.5%→18.4%）均因对照臂误分未触发 S_insuff 而未能减少泄露（图 1C）。"
            ),
            (
                None,
                "为无跨模型混杂地拆解各组件（五阶段瀑布消融见附表 S2），我们在单个拟合 OpenKitTransferModel 内开展单线程 2×2 因子消融（含内置封闭模式；图 1D–E；附表 S43–S44）。"
                "在 BMMC 16 项缺失情景（图 1D）中，封闭模式均值 FAR@10% 达 15.1%（Fold A 30.1% / Fold B 0.2%），单箱 Unknown 恶化至 24.6%（44.2% / 5.0%，混杂缺失髓系与 B 谱系），"
                "而供者和谐化多簇 OOD 将误差压降至 0.31%（0.46% / 0.17%，AURC = 0.3164，在统一单线程 BLAS 1/1/1/1 下与附表 S4 和表 3 完全一致）。在跨平台 Wilk Seq-Well 五随机种子轨迹（图 1E）中，"
                "锚点重中心化在 5/5 种子下将距离门控触发率压低 13.0 倍（23.1% → 1.8%）、联合 OOD 减半（27.3% → 12.2%）并显著改善单箱误差（7.5% → 4.9%），但在多簇分支中使 "
                "Seq-Well 误差由 1.3% 略升至 2.9%（略高于封闭模式 2.5%；而在 GSE155673 上改善或持平：14.1% → 12.9%）。因此我们保留 enable_anchor_recenter = True 作为防范跨平台"
                "距离饱和的保守默认值，同时支持用户按需关闭。"
            ),
            (
                None,
                "在覆盖 min_group_prop = 0.0 与 0.005 双阈值的 20 次全局零假设置换（共计 360,000 次检验，横跨 BMMC 4v4、E-MTAB 96 供者分中心 12 态及 OpenKit RNA 迁移状态；附图 S1C；附表 S3）中，"
                "p_within < 0.05 均贴合 5% 名义水平（BMMC 4.37%/4.36%，E-MTAB 12 态 5.12%/5.13%，E-MTAB OpenKit RNA 5.22%/5.20% [精确 5.205%]），Berger 1× IUT 保持保守（1.18%–1.99%），"
                "名义 BH FDR ≤ 0.05 与 ≤ 0.10 跨全部 120 次置换均保持精确 0.00% 假发现——即便 min_group_prop = 0.005 在 20/20 次 E-MTAB 置换中主动触发 S_insuff 亦零膨胀。在真实 96 供者 E-MTAB-10026 "
                "比例与协变量上开展的 20 重复已知注入半合成压力测试（80% 未注入基因 δ_within ≡ 0，20% 注入 1.45× 状态内变化；附表 S56）进一步验证：单臂浆母细胞下 OpenKit 名义 "
                "FDR ≤ 0.05 未注入经验 FDP 为 0.37%（检出率 83.7%，对比全队列 PB 6.46%）；单臂 CD14_Mono 下 OpenKit 与 2W_Shared2IUT 跨 20 次重复均实现 0.0 例未注入误报"
                "（0.00% FDP 对比 PB 34.12%），以全组织检出率（32.1% 对 47.7%）换取零泄露。"
            ),
            (
                "人类骨髓中的防御性谱系缺失保护与匹配参考权衡",
                "在 BMMC GSE194122 上，真值严格源自 134 种表面蛋白抗体（CLR），全部 16 种方法仅接收跨中心未见供者 RNA（Fold A：供者 6–9；Fold B：供者 2–5）[@LueckenBMMC2021]。"
                "在 Fold A 同时缺失髓系与 B 谱系（n = 4,515；图 2A–B）时，OpenKit 将 78.5% 缺失 B* 细胞路由至 OOD_3、66.7% 缺失 Myeloid* 路由至 OOD_1/OOD_4（28.0% 溢出至邻近 HSPC），"
                "同时保持 Erythroid/HSPC/NK 85.0%–92.7% 的对角保真度。受初始 T 细胞共享转录程序（CCR7⁺/TCF7⁺）及 CD4 mRNA 稀疏捕获影响，42.2%–43.2% 的建模 CD4/CD8 T 细胞共分流至 OOD_2——"
                "在稀释具名 T 细胞计数的代价下保全了全组织状态内归因。"
            ),
            (
                None,
                "将谱系缺失（图 2C–D，16 组合）与匹配 7 谱系参考（图 2E，10 组合，零谱系缺失）在同一 FAR@10% 尺度上下对齐清晰展现了 OpenKit 在统一单线程官方基线下的骨髓鲁棒性（附表 S4–S5）。"
                "在缺失情景下（图 2C–D），OpenKit 以 0.31% 两折均值 FAR@10%（Fold A 0.46% / AURC 0.3468；Fold B 0.17% / 均值 AURC 0.3164）位居全部 16 方法 #1——略胜无参考 Soft-kMeans-Nbhd（0.33%），"
                "并较官方 BiocPy SingleR 0.5.0（均值 1.56% / Fold A 3.00%）低 5.0–6.5 倍、较 Harmony（2.21%）低 7.1 倍、较 GPU scANVI OpenOOD（2.90%）低 9.3 倍、较官方 CellTypist 1.7.1（均值 17.23% / Fold A 32.92%）"
                "低 55.0–71.6 倍、较 Simple 1-Bin（24.60%）低 79 倍、较全队列 PB（68.62%）低 >200 倍。更为关键的是，在零缺失的匹配 7 谱系参考（图 2E）上，OpenKit 同样以 5.07%（Fold A 5.13% / B 5.00%，AURC 0.3451）"
                "位居全部 16 方法 #1，优于 GPU scANVI OpenOOD（5.43%）、Simple 1-Bin（5.43%）、Soft-kMeans-Nbhd（7.53%）、Harmony（8.20%）、官方 SingleR 0.5.0（11.00%，高 2.17 倍）及官方 CellTypist 1.7.1（11.50%，高 2.27 倍）。"
                "在 BMMC Emergent4 上 OpenKit 亦居参考锚定方法 #1（48.92% 对官方 CellTypist 64.59%、官方 SingleR 68.33%）。"
            ),
            (
                "球面 OOD 门控在五项跨平台迁移中抑制距离饱和",
                "将 10x 3' 健康 PBMC 参考 [@Hao2021] 迁移至 Wilk Seq-Well 微孔 COVID-19 队列（44,721 细胞，13 供者）[@Wilk2020]（图 3A）显示，未校准参考 PCA 基线（RefPCA-Uncal）"
                "距离门控泛滥至 73.5%，而 OpenKit 锚点重中心化球面门控将其压低 44 倍至 1.65%（联合 OOD 12.1%）。跨全部五项跨平台迁移（图 3B；附表 S6），距离门控均骤降"
                "（Seq-Well 73.5%→1.65%，多批次 RA 52.0%→1.49%，10x 5' Liu 39.3%→0.21%，MARS-seq 20.5%→0.00%，5' 疫苗 3.3%→0.61%），MARS-seq 稀疏数据经置信门控将"
                "恶性浆细胞分流至 OOD（71.6%）并将 AURC 由 0.0523 改善至 0.0390。在 Wilk 中全部 4 种未建模谱系（RBC* 62.4%、Platelets* 38.3%、Granulocytes* 35.7%、γδ T* 21.2%）"
                "位列 OOD 富集前四（图 3C；附表 S7），但绝对 OOD 召回跨度为 21.2%–62.4%，且建模细胞毒性 CD8 T 因与 NK/γδ T 共享毒性程序呈现 19.7% 联合 OOD。"
            ),
            (
                None,
                "留一供者刀切法森林图（图 3D；表 2；附表 S8–S13）揭示了注释粒度对跨平台归因的决定性影响：在 AuthorCoarse13 上 OpenKit FAR@10% 为 3.33%（AURC = 0.3776），优于 Soft-kMeans-Nbhd（4.00%）、"
                "Harmony（9.33%，12/13 胜）、Scanpy（11.00%，12/13）与全队列 PB（52.00%，13/13），而官方 CellTypist（0.33%）与官方 SingleR（0.67%）在掩盖发育中性粒细胞的粗粒度上点估计略低（95% CI 均跨零）；"
                "而在保留发育中性粒细胞与浆母细胞的细粒度 AuthorFine20（附图 S4B；附表 S8）上，OpenKit 以 2.00% FAR@10%（AURC = 0.3180）断层位居全部 13 方法 #1，远胜 GPU scANVI OpenOOD（2.33%）、官方 SingleR"
                "（10.00%，差 5.0 倍）、Soft-kMeans-Nbhd（18.00%，差 9.0 倍）及官方 CellTypist（19.67%，差 9.8 倍）。在 GSE155673（n = 12）[@Arunachalam2020] 上，OpenKit（14.00%，AURC = 0.3733）优于 "
                "Soft-kMeans-Nbhd（17.00%）、官方 SingleR（25.00%，12/12 胜）、官方 CellTypist（29.33%，12/12 胜）、Harmony（30.33%）、scPoli OpenOOD（31.33%）与 PB（49.33%），而 GPU scANVI OpenOOD（8.33%）与单箱基线（8.33%–11.33%）领先点估计。"
            ),
            (
                "三项预锁定回顾性外部临床队列验证（148 名供者）",
                "在三套未参与调参的回顾性外部队列（288,587 细胞，148 供者；图 4A、C–D；表 2；附表 S14–S23、S37–S39）中：在板式 MARS-seq 66 供者骨髓瘤（由不含专职 SDC1⁺/XBP1⁺ 浆细胞态的 "
                "7 谱系 10x 3' BMMC 迁移）[@Ledergor2018] 上，由于该队列高度由状态内信号主导（77% 真阳性），全部调用 CPU 方法在名义 FDR ≤ 0.05 下均取得 0.00% 经验 FAR（OpenKit 620 调用，"
                "B 缺失 842 调用，对照 PB 1,494 与官方 CellTypist 1,229；附表 S14）。OpenKit（AURC 0.0390；B 缺失 0.0393 排 #10/13，附图 S4A）优于 Harmony（0.0412，13/22 胜）、官方 SingleR（0.0419，15/22 胜）、"
                "RefPCA-Uncal（0.0523）、scANVI OpenOOD（0.0549，1 调用）与 scPoli OpenOOD（0.0873），而官方 CellTypist（0.0363）、封闭、单箱、Soft-kMeans-Nbhd（0.0384）及 PB（0.0327）在全曲线 AURC 上略低。"
            ),
            (
                None,
                "在 10x 5' Liu 46 供者 COVID-19（~COVID+age+sex）[@Liu2021] 中，OpenKit 取得全部 15 种调用方法最低的名义 FDR ≤ 0.05 经验 FAR（10.69%，优于 GPU scPoli OpenOOD 10.88%、scANVI OpenOOD 10.99%、"
                "官方 CellTypist 11.32%、Soft-kMeans-Nbhd 11.91%、Harmony 13.58%、官方 SingleR 15.36% 及全队列 PB 24.77% — 较 PB 降 2.32 倍；图 4C–D），拦阻 72.6%（238/328）PB 假阳性并 100% 排除 8/8 例组成主导基因"
                "（NRGN、TPM4、LST1、CUX1、LYN、UNC119、MPP1、FAM110A；附表 S20），确认 752 例状态内 DE（842 总调用，召回 61.5% 对 PB 81.4%）。在多批次 RA 36 供者外周血（~RA+sex+age [CELLxGENE development_stage]+batch）"
                "[@Binvignat2024] 中，OpenKit 在自然（0.5644）与 Mono+B 缺失（0.5665）情景均居 16 方法 AURC 第一，且删组刀切法对 Harmony、官方 SingleR 与官方 CellTypist 均取得 17/18 块胜出（单队列 95% CI 均跨零；图 4A；表 2）。"
            ),
            (
                "正交表面蛋白审计与盲态 96 供者 192-ADT 高覆盖运行边界",
                "在 GSE155673 纯 39-ADT 去标记基因集（图 4B；附表 S26–S27）上，多谱系缺失情景下 OpenKit 达 18.7%（图 4B 展示方法中排 #2/8，优于 Scanpy 19.7%、scPoli OpenOOD 21.8%、官方 CellTypist 22.2%、"
                "官方 SingleR 22.9%、Harmony 23.9%、PB 28.2% 与 Soft-kMeans-Nbhd 31.3%，次于 Simple 1-Bin 8.8%、同平台 GPU scANVI OpenOOD 13.0% 与 Hard LogReg 18.3%）；而缺少 CD41/CD235a 抗体的粗粒度 8 门自然真值下，"
                "全部开放集与邻域方法因粒度失配表观误差均高于封闭 8 态分类器（7.8%–13.0%）。"
            ),
            (
                None,
                "其次，我们在 Stephenson E-MTAB-10026（96 名基线 ADT+ 供者，214,362 PBMCs，~COVID+Site+Sex+Age_z；Hao 8 态覆盖率 92.7%、12 态下 0 个 S_insuff；候选队列 GSE228597 "
                "[@Blum2024] 因 100% 病例–批次共线性建模前排除）[@Stephenson2021] 上实施时间戳锁定盲态验证，并列报告 CanonicalGate 与 CrossSite 两套预设零 RNA 192-ADT 蛋白真值"
                "（一致率 68.55%，协议详情见补充说明 S5；附图 S5；表 2；附表 S46–S50）。OpenKit 单线程纯 CPU 耗时 32.6 s（内置封闭模式 22.5 s），远快于 RTX 5090 GPU scAdam（52.3 s [@scAdam2026]）、"
                "scANVI（142.4 s）与 scPoli（1,715.4 s）。纯 192-ADT OOD 富集将未建模 Platelet_CD41*（42.4%）、MAIT_Va72*（23.8%）、HSPC_CD34*（23.2%）排名前三（RBC_CD235ab* 13.4%，"
                "仍有 57.6%–86.6% 未建模细胞逃逸 OOD；建模谱系 1.1%–5.7%，细胞毒性 CD8_T 为 13.7%）。生物学决策审计（附表 S49–S50）显示：全部三分解方法在 92 个纯组成基因上均保持 0/92 误报"
                "（全队列 PB 误报 26/92）；在血小板富集的细胞骨架基因 TPM4 上（血小板扩增 1.92×，协变量校正 p = 0.134；混合真值 GT_β_within = 0.21 对 GT_β_shift = 0.19），所有开放集方法均弃权"
                "而 Harmony 与 PB 判为状态内；在 7 个蛋白证实的单核细胞干扰素基因中（附表 S50），OpenKit 检出 2/7（IFI44L、EPSTI1；scPoli 漏检），漏检 5/7（ISG15、MX1、IFIT3、OAS1、IFI6；"
                "对照 scAdam 3/7、PB 6/7）。尤为关键的是，将全部 E-MTAB-10026 评估严格统一至同一 V24 规范 3,000 基因集合（547 CanonicalGate TP、482 CrossSite TP、全部 7/7 单核 ISG；图 7C；附表 S60–S61）后，OpenKit-Gated Two-Stage edgeR（结合 Liu–Xie Cauchy ACAT [@ACAT2020] 与一阶段守恒门控 R_within ≥ 0.50 & unident_frac ≤ 0.25，全基因集合保守 BH-FDR）100% 召回全部 7/7 单核细胞 ISG（IFI44L、EPSTI1、ISG15、MX1、IFIT3、OAS1、IFI6；门控 FDR 3.13×10⁻⁷ 至 8.60×10⁻⁶；单态 CD14_Mono log2FC +1.18 至 +2.47）及 3/3 经典 S100 警报素（FDR 3.63×10⁻¹⁰ 至 8.19×10⁻⁷），同时 100% 阻断 6/6 纯组成陷阱基因（CD3E、CD3D、IL7R、CD3G、LTB、LYZ；无门控 ACAT 误报其中 4/6，门控后全部归为 FDR = 1.00）并拦阻混合标志物（TPM4、VCAN、CD14、NCR3，同时未建模 MAIT 基因 KLRB1 经由真实的淋巴细胞下调通过一阶段门控 R_within = 0.724 并以 FDR = 1.04×10⁻⁴ 进入二阶段，体现了单纯阈值边界上的合理取舍；补充说明 S5）。进一步对 192-ADT CanonicalGate CD14_Mono 进行三重多模态血小板双细胞剔除审计（图 7C 插图；附表 S61）证实：即便在超严格剔除（AB_ITGA2B < 0 & AB_SELP < 0 & PPBP = 0 & PF4 = 0；16,792 个超纯单核细胞，49 名供者）后，TPM4 仍呈强内在单核上调（log2FC = +1.05，p = 5.58×10⁻¹¹，FDR = 3.35×10⁻⁸），明确全组织 TPM4 属“血小板扩增 + 单核细胞真实内在激活”混合信号。在统一 3,000 基因的同口径单线程 CPU 对比（附表 S60；附图 S5B；与附表 S46/S57 间 ≤ 0.3–0.7 pp 差异源自统一 3,000 基因集合上的单线程独立抽样重拟合）中，OpenKit 封闭模式在默认 0.0 下同时优于官方 SingleR 0.5.0（36.0%/0.6305）与官方 CellTypist 1.7.1（40.7%/0.6451，209.4 s CPU；OpenKit 封闭 35.7%/0.6255），OpenKit 开放模式全面胜过 CellTypist（而在此 >92% 高覆盖天然队列且 min_group_prop = 0.0 下，SingleR 0.5.0 在双真值 FAR@10% 与 AURC 上 4/4 优于 OpenKit 开放模式，诚实界定默认开关边界），且在 0.005 下 OpenKit 封闭居 AURC 第一（0.6027）、OpenKit 开放居两套真值 FDR ≤ 0.05 经验 FAR 最低（30.1% CanGate / 36.4% CrossSite）。"
            ),
            (
                None,
                "然而，在该 >92% 高覆盖天然队列且默认 min_group_prop = 0.0 下，OpenKit 开放集多簇模式强制前 10% 覆盖排名 #9/10（CanonicalGate 40.0% / 名义 FDR ≤ 0.05 经验 FAR 48.4%；"
                "CrossSite 43.0% / 51.5%），既未优于亦未在 ±2.0 pp 内等效于强基线——落后于全队列 PB（28.7% / 40.0%，CanonicalGate ΔFAR@10% = +11.33 pp，0/21 胜，源于重症 COVID 前 10% 由全局 ISG "
                "主导且 PB 跳过 IUT 检验，尽管 PB 在 FDR ≤ 0.05 下误报 26/92 纯组成基因）、scAdam 1-Bin（32.7% / 37.7%；CanonicalGate ΔAURC = +0.0423 [+0.0045, +0.0801]）、scAdam OpenOOD"
                "（38.0% / 41.0%；ΔAURC = +0.0080 [+0.0009, +0.0151]）、Harmony（34.7% / 39.3%）与 scANVI OpenOOD（38.7% / 42.0%；附图 S5B–C；表 2；附表 S46–S47）。名义 BH FDR ≤ 0.05 "
                "出现 48.4%–51.5% 经验 FAR 的直接原因在于：OpenKit 检验 1× 主导零假设（|β_within| ≤ |β_shift|），而基准真值标注器要求严格 1.5× 边界（将 1.0–1.5× 混合基因计为误判），并叠加 8 态 RNA 对 "
                "12 态 192-ADT 的粒度失配。关键在于，在同一 openkit-sc 包内切换至内置封闭模式（enable_ood = False：35.0% / 39.3%，22.5 s CPU，CanonicalGate FDR FAR 46.5%）或单箱模式"
                "（n_ood_clusters = 1：34.3% / 38.7%）即可在 CanonicalGate 挽回 5.0–5.7 pp、在 CrossSite 挽回 3.7–4.3 pp（CrossSite FDR FAR 由 51.5% 略升至 52.9%–53.7%），直接确立了下文部署工作流"
                "中的 >92% 高覆盖切换边界。"
            ),
            *_v25_sinsuff_paragraphs_zh(),
            (
                "OpenKit-Gated 两阶段计数 DE 根除 NB 陷阱串漏并驱动零删除骨髓瘤自然发现",
                "为彻底消除基于自身线性后端评估的循环性并修复传统假设独立的 Stouffer 聚合缺陷，我们构建了独立非循环 Gamma–Poisson 负二项（NB）原始计数真值基准（3 重复 × 1,500 基因 × 32 供者，共 5 情景，含共享供者随机效应、单谱系限制性差异表达与纯零假设 PureNull，全程采用相关性严格有效的 Liu–Xie Cauchy ACAT 联合检验 [@ACAT2020]；图 7A–B；附表 S59）。完整参考组成偏移下，OpenKit-Gated Two-Stage PyDESeq2 取得全部计数 DE 流程最低 FDP（4.06%；edgeR 5.58%）、0.00% 陷阱假阳性与 91.9% 召回（较线性 OpenKit_3Way 76.3% 跃升 +15.6 pp）。一旦参考缺失 2 谱系（NB_OmittedLineages_2Missing）或出现单臂新发态（NB_SingleArm_Emergent_Sinsuff），即便采用严格 ACAT 聚合的官方 SingleR/CellTypist + PyDESeq2/edgeR/limma 仍崩溃至 45.1%–64.0% 与 53.7%–63.5% FDP（陷阱误报高达 52.2%–100.0%），而仅在细胞层剔除 OOD 的无门控两阶段消融（OpenKit_Ungated_Sshared_edgeR）亦因边界误分串漏残留 31.9% / 25.2% FDP（43.1% / 51.7% 陷阱误报）。施加 OpenKit 一阶段基因级守恒门控（R_within ≥ 0.50 & unident_frac ≤ 0.25，全基因集合保守 BH-FDR）后，泛谱系情景全部重复中的陷阱假阳性彻底清零至 0.00%，整体 FDP 压低 5–7 倍至 9.50%/2.52%（PyDESeq2）与 11.40%/10.75%（edgeR），并将缺失情景召回率由 70.3% 跃升至 88.3%/88.2%（+18.0 pp）。第 5 情景非循环单谱系差异表达（NB_SingleLineageDE_Omitted2，仅 CD4_T 与 B_Cell 发生 2.0×/0.5× 差异表达而 pan-DE = 0）进一步暴露线性与计数流程边界：线性加减 OpenKit_3Way 因小比例谱系稀释全组织均值而掉至 0.0% 召回，官方 SingleR/CellTypist 联合 ACAT 在高召回（96.0%–99.3%）下爆发 37.3%–61.6% FDP 与 42.7%–81.8% 陷阱误报（无门控 S_shared edgeR 亦达 33.4% FDP / 47.1% 陷阱误报），而 OpenKit-Gated 两阶段将灵敏度从 0.0% 救回至 41.8%–42.0%（PyDESeq2 FDP 17.57%，edgeR 17.90%），同时将陷阱误报压降 180–400 倍至 0.24%。纯零假设下 OpenKit_3Way 保持 0.00 次调用、Gated PyDESeq2/edgeR 保持 0.33/0.67 次/1,500 基因（与官方 SingleR 及无门控基线持平，零选择后膨胀）。"
            ),
            (
                None,
                "进一步在零人工细胞删减的 66 供者人类多发性骨髓瘤（GSE117156，54,753 细胞，55 例骨髓瘤对 11 例对照；天然包含单臂 Stroma 329 vs 0、Platelets 26 vs 0、稀疏 T 细胞 589 vs 8、cDC1 290 vs 15 与 RBC 242 vs 15；图 7D；附表 S62）[@Ledergor2018] 中，直接迁移健康 Hao 8 态参考并在 min_group_prop = 0.005 下自然触发 2 个 S_insuff 区室（DC_pDC 捕获 62.3% cDC1，OOD_4 捕获 19.5% RBC 与 9.9% 恶性浆细胞）。对照作者纯浆细胞独立 edgeR 真值（975 个强状态内驱动基因，22 个非浆细胞单臂陷阱标志），6 种流程（附表 S62）完整对比显示：OpenKit_3Way 成为唯一实现 0/22（0.0%）自然陷阱零误报的方法（593 调用，52.9% 召回）；在 94.8% 浆细胞主导样本上，官方 CellTypist + edgeR ACAT 取得 99.8% 召回与仅 1/22（4.55%）陷阱，WholeCohort edgeR QL 为 99.5% 与 3/22（13.64%），SingleR + edgeR 与无门控 S_shared 均为 5/22（22.73%）；OpenKit-Gated Two-Stage edgeR 将真实浆细胞内驱动发现召回率由 52.9% 提升至 69.7%（1,102 次 FDR ≤ 0.05 调用），发掘蛋白稳态、蛋白酶体、分子伴侣、翻译与氧化磷酸化核心驱动基因（PPIA +2.81、NDUFS2 +2.03、ATP5MF +1.95、UBA52 +1.90、RPL32 +1.85、RPS19 +1.77 [由一阶段 FDR 0.208 救回至 6.92×10⁻⁷]、PSMB4 +1.76、MYL12A +1.72、CCT4 +1.66、DNAJA1 +1.56）。逐基因审计全部 22 个天然陷阱严格划分为 10 + 8 + 4 = 22（附表 S62）：10/22 未通过一阶段守恒门控（含 5 个无门控假阳性中唯一被门控拦截的 VCAM1，R_within = 0.428、FDR 由 0.01424 阻断至 1.000，以及 HCST/MARCKS/ITGB2/DEK/GLUL/FCMR/RGS10/EPB41/ITGB1），8/22 实际通过了一阶段门控（R_within = 0.501–0.825：S100A4、FYB1、PIP4K2A、CD81、TYROBP、SYNE2、LCP1 与 HBB）并主要因二阶段 S_shared 检验本身不显著（FDR = 0.093–0.898）而未入榜，其余 4/22 陷阱（VCAN、APOE、CA1、SLC40A1；18.18%）在极度单型浆细胞骨髓中通过了双阶段检验，明确 OpenKit-Gated 在此类极端高同质性临床队列中应与 OpenKit_3Way（0/22 陷阱）联合判读。"
            ),
            (
                None,
                "为直接回应统计加权与经典从头聚类流程对比，我们在 E-MTAB-10026（96 供者，3.9× 细胞数跨度）、Wilk Seq-Well（13 供者）及 BMMC 全部 30 组合上开展了系统审计（附表 S58）。"
                "第一，通过可选 donor_weights 将默认等权供者 OLS 替换为按 √N_d 或 N_d 加权的共享 WLS 投影后，命题 2 守恒误差仍严格保持 ≤ 3.84 × 10⁻¹⁵，状态内效应高度一致（Pearson r = "
                "0.995–1.000 [E-MTAB/BMMC]、0.979–0.995 [Wilk]；Spearman ρ = 0.986–1.000 [E-MTAB/BMMC]、0.937–0.983 [Wilk]），且默认等权 OLS 在 E-MTAB-10026 与 Wilk 上持平或优于按细胞数加权的 WLS，并在 BMMC Omit16 上相差在 0.02 pp 以内"
                "（E-MTAB CanGate 40.0% 对 44.3%；Wilk 3.3% 对 7.7%；BMMC Omit16 0.31% 对 0.29%），实证支持将每位供者作为等权独立生物重复 [@muscat2020, Squair2021]。第二，我们将严格组盲的"
                "从头 PCA + 供者 Harmony + Leiden 聚类（res = 0.5/0.8，零参考图谱）分别接入（a）细胞数加权逐簇 log2(CP10K+1) 伪体 Smyth EB（比例加权 Stouffer meta-t 与 Cauchy ACAT omnibus："
                "StratLog2EB_Meta / StratLog2EB_Omnibus）及（b）OpenKit 命题 2 引擎（DeNovo_HarmonyLeiden_OpenKit3Way；附表 S58）。由于 StratLog2EB 检验的是逐簇存在性零假设（H0: β_k = 0）而非 "
                ">1.5× 全组织主导性，其在状态内主导的 E-MTAB-10026 前 10% 排序表现突出（17.7% CanGate / 28.7% CrossSite），但在名义 FDR ≤ 0.05 下触发 2,168–2,350 次调用（对照全组织主导真值表观 FAR "
                "75.9%–83.7%，反映对混合/双向基因的合理检出及同供者跨簇 Stouffer Z 相关性，并在 BMMC Omit16 与 Wilk 呈现 45.4%–54.3% / 27.7%–34.7% 表观 FAR）。将同一套从头 Leiden 聚类直接接入 "
                "OpenKit 命题 2 引擎后，立刻恢复精确守恒（≤ 3.58 × 10⁻¹⁵）及 0.50% BMMC Omit16、29.0% BMMC 新发态、6.7% Wilk 误差与 48.5%–49.2% CanGate / 52.9%–53.2% CrossSite E-MTAB FDR FAR——"
                "证明无图谱时的无缝兼容性，而参考锚定 OpenKit 在 BMMC Omit16（0.31% 对 0.50%）与 Wilk（3.33% 对 6.7%）上更优并赋予跨队列具名状态对齐（端到端 32.6 s 对从头 Leiden 30.0–55.8 s）。"
            ),
            (
                "人类椎间盘退变九队列临床压力测试：内皮审计与年龄混杂边界",
                "我们在由 9 个公开队列构成的人类椎间盘退变（IVDD）临床压力测试图谱（374,508 细胞，54 名独立供者）上开展了真实临床失效审计：7 队列多解剖区室发现图谱（253,686 细胞，27 供者："
                "183,344 髓核 NP [72.3%]、33,366 纤维环 AF [13.2%]、36,976 软骨终板 CEP [14.6%]，整合手术 NP 与尸体/器官供者 NP/AF/CEP 及 Modic CEP）、外部尸体 NP GSE230809（59,943 细胞，11 供者）"
                "与外部手术 NP GSE153066（60,879 细胞，16 供者；图 5A–E；附表 S28–S31、S35–S36）[@Gan2021, Cherif2022, Tu2022, Han2022, Ling2022, Swahn2024, ZhangY2021]。健康成人髓核生理上无血管，"
                "而手术突出标本可能混入血管化边缘及浸润白细胞；关键的是 PECAM1（CD31）除内皮外亦共表达于髓系/白细胞。联合审计原始 PECAM1⁺ 与内皮特异基因（CDH5⁺、VWF⁺、CLDN5⁺）及白细胞标志"
                "（PTPRC⁺、CD68⁺；图 5B；附表 S35）证实：尸体 GSE230809 内皮几近缺失（PECAM1⁺ 0.030% [18/59,943]、CDH5⁺ 0.012%、VWF⁺ 0.140%、CLDN5⁺ 0.137%，纯内皮 PECAM1⁺ & [CDH5|VWF|CLDN5]⁺ & PTPRC⁻ "
                "= 0.000% [0/59,943]），多区室发现图谱 PECAM1⁺ 为 4.23%（NP 5.70% / AF 0.58% / CEP 0.24%，CDH5⁺ 1.34%、VWF⁺ 1.48%、CLDN5⁺ 2.11%）；且彻底澄清了手术 GSE153066——尽管 5.23%（3,184/60,879）"
                "细胞表达 PECAM1，其中 60.3%（1,920/3,184，占队列 3.15%）为 PTPRC⁺ 或 CD68⁺ 浸润髓系/白细胞，真正内皮特异标志仅为 0.24%（CDH5⁺）、0.21%（VWF⁺）、0.28%（CLDN5⁺）及 0.22%（纯内皮）。未中心化封闭迁移在 "
                "GSE230809 中将 11 名供者等权均值 88.1%（健康 84.4% / 退变 89.5%）误判为内皮，OpenKit 封闭模式压降至 8.23%、开放模式降至 1.15%（80.68% 联合 OOD 路由至 ≤ 4 亚簇）；而在手术 GSE153066 "
                "中 OpenKit 封闭（0.52%）与开放（0.43%，23.29% 联合 OOD）准确贴合真实内皮丰度（0.22%–0.28%）。"
            ),
            (
                None,
                "遵循预锁定外部复制协议（图 5C；附表 S31），GSE230809 两项主终点均落于负值区间且低于 +0.10 门槛（ΔR = −0.0885 与 −0.1367），触发阴性复制边界报告。"
                "供者精确年龄（图 5D；附表 S36）暴露健康对照（21–27 岁）与退变组（37–68 岁）存在 10 年零重叠断层，~Deg + Age 校正（守恒误差 6.99 × 10⁻¹⁵）致名义 p_dom < 0.05 基因"
                "由 804 锐减至 449（0 例 FDR ≤ 0.05），证实年龄与退变无法分离。在年龄部分重叠的手术 GSE153066（仅 1/8 对照 ≥ 38 岁：32–40 岁 对 38–47 岁）中，~Deg + Age + Sex 校正"
                "（守恒误差 1.24 × 10⁻¹⁴）仅检出 50/19,339（0.26%）个名义 p_dom < 0.05 基因——低于 1.23% 单线程 BMMC 全局零假设 IUT 水平（全基因组 BH FDR = 1.00；图 5E 仅作命题 2 协变量守恒示意）。"
            ),
            (
                "稀疏配对对照、九情景帕累托前沿、CPU 扩展性与部署工作流",
                "在跨化学配对纵向疫苗对照（GSE164378 10x 5' + 54-ADT，同一批 8 名志愿者 P1–P8，49,147 细胞，~Day2 + Donor；图 6A；附图 S3B；附表 S24–S25、S40）[@Hao2021] 中，仅 85/3,000（2.8%）"
                "基因为真实状态内信号，强取前 10% 存在 71.7% 理论误报下界；而在名义 BH FDR ≤ 0.10 下，OpenKit、Harmony、scANVI 与 scPoli 均稳健弃权（0 次调用，经验 FAR N/A，"
                "守恒误差 1.85 × 10⁻¹⁵），而全队列 PB 触发 44 次调用（经验 FAR 63.6%）。"
            ),
            (
                None,
                "综合统一单线程 BLAS 下的九大高信号基准（跨 6 独立队列、480,051 细胞）与 16 种方法（表 3；图 6B；附图 S1A、S2；附表 S32–S34），OpenKit 取得全部 16 方法最低九情景平均 FAR@10%（12.48% 对 Soft-kMeans-Nbhd "
                "13.02%、GPU scANVI OpenOOD 13.06%、官方 SingleR 15.95%、Harmony 17.10%、官方 CellTypist 18.15%、Scanpy 19.19% 与 PB 39.47%），并在 14 种参考锚定方法中全面位居平均 FAR@10%（12.48%）、FAR@20%（21.16%）与 "
                "AURC（0.3934）第一，囊括表 3 四列严格最优（均 FAR@10%、BMMC 缺失16 0.31%、BMMC 匹配10 5.07%、RA 自然 AURC 0.5644）。精确双侧配对 Wilcoxon 检验证实 OpenKit 跨九情景显著优于 GPU scPoli OpenOOD"
                "（FAR@10% p = 0.0391、FAR@20% p = 0.0156、AURC p = 0.0039）、Scanpy（三项均 p = 0.0156）、Harmony（FAR@20% p = 0.0078、AURC p = 0.0039）、scANVI Closed（FAR@10% p = 0.0469、FAR@20% p = 0.0391）、"
                "RefPCA-Uncal（p = 0.0391/0.0391/0.0078）及全队列 PB（p = 0.0078/0.0078/0.0117）；按 6 独立队列折叠后在 AURC 上对 Harmony 与 scPoli OpenOOD 均 6/6 全胜（p = 0.0312）。对照官方 SingleR 0.5.0 与 CellTypist 1.7.1，"
                "OpenKit 平均 FAR@10% 低 3.47 与 5.67 pp 且 AURC 胜出 7/9 与 6/9 情景（p = 0.1289 / 0.1641），并将九情景最坏参考锚定遗憾由 19.41 / 21.00 pp 压缩至 5.67 pp。无参考 Soft-kMeans-Nbhd 均值 21.10%/0.3919 略优但多批次外周血 RA "
                "退化至 0.5924 且缺乏具名三分解守恒。OpenKit 一次性参考拟合耗时 9.36 s（10k Liu）或 14.95 s（15.9k Hao），拟合后查询呈线性 O(N) 纯 CPU 扩展（80,000 细胞仅 4.69 s；图 6C；表 4）。图 6D 总结了 openkit_decompose_anndata() "
                "实用流程：高覆盖 >92% 参考切换 enable_ood = False，缺失/跨平台保持默认 enable_ood = True，大队列（n_arm ≥ 20 / N_arm ≥ 20,000 细胞）启用 min_group_prop = 0.005。"
            ),
        ],
    ),
    (
        "讨论",
        [
            (
                "防御性开放集核算、比例自适应 S_insuff 救济与核心机制",
                "同模型 2×2 消融（图 1D–E）、四方法 S_insuff 验证（附图 S6；附表 S51–S56）与多队列比例自适应扫描（附表 S57）厘清了三项核心机制：第一，谱系缺失下供者和谐化多簇 OOD 细分"
                "（而非单箱 Unknown）将骨髓误差由 24.6% 压至 0.31%；第二，锚点重中心化将跨平台距离门控饱和压低 13 倍（对 RefPCA-Uncal 44 倍），下游效应呈队列依赖；第三，显式隔离 S_insuff 消除单臂泄露，"
                "且比例自适应支持（min_group_prop = 0.005）基于 O(ε·N_arm) 误分缩放规律彻底破解大队列端到端 RNA 串漏（6/6 架构真实缺失 CD14_Mono 不可辨识误报全部清零至 0.0%，在 Liu/RA/MARS-seq 三套独立大队列上"
                "安全无害，并在探索性事后敏感性中将天然 E-MTAB-10026 FAR@10% 由 40.0% 降至 26.0%、内置封闭模式由 35.0% 降至 24.7%），按队列规模区分小队列默认 0.0 与大队列（n_arm ≥ 20 / N_arm ≥ 20,000 细胞）0.005。"
            ),
            (
                "在 2023–2026 单细胞推断与开放集方法版图中的定位",
                "十套队列评测界定了清晰的互补生态位而非泛化通吃。近期共识与开放集注释器（PopV [@PopV2024]、CellHint [@CellHint2023]、scTab [@scTab2024]、CellMemory [@CellMemory2025]、scAdam [@scAdam2026]）"
                "及单细胞基础模型（Geneformer、scGPT、SCimilarity [@Geneformer2023, scGPT2024, SCimilarity2025]）聚焦细胞级表征或未知态识别，未将 OOD 亚簇与供者级协变量三分解守恒相耦合；与零样本独立基准证明轻量线性模型"
                "可匹敌基础模型 [@Boiarsky2024, Kedzierska2025] 一致，OpenKit 五头纯 CPU 集成仅需 32.6 s（封闭模式 22.5 s）处理 21.4 万细胞（较官方 CellTypist 快 8.5 倍），并在非循环 NB 基准（泛谱系 2.5%–11.4% FDP 与 0.00% 陷阱误报、单谱系差异表达 17.6%–17.9% FDP 与 0.24% 陷阱误报，对比官方 ACAT 37.3%–64.0% FDP；"
                "附表 S59）与表 3 九情景总榜上确立防御优势（同时在 BMMC 缺失与匹配参考以及 Wilk Fine20 均居第一）。相反，在 >92% 高覆盖天然队列且 min_group_prop = 0.0 下，封闭或单箱模型可持平或优于多簇开放集（盲态 E-MTAB 下 "
                "scAdam 1-Bin 32.7%、内置封闭/单箱模式 35.0%/34.3% 优于多簇 40.0%，且封闭模式同口径胜过官方 SingleR/CellTypist 而 SingleR 0.5.0 在 4/4 指标优于开放模式，附表 S60；两阶段 S_shared CD14_Mono→edgeR 恢复全部 7/7 单核 ISG 与 3/3 S100 并经超纯血小板剔除验证内在 TPM4 上调，附表 S61）；同时在极端 94.8% 浆细胞主导天然骨髓瘤中，官方 CellTypist + edgeR ACAT 在浆细胞与单臂陷阱上优于门控模型（99.8% 召回 / 1/22 陷阱对 69.7% / 4/22），凸显仅 OpenKit_3Way（0/22）具唯一完全陷阱免疫性与两阶段互补价值（附表 S62）。附表 S58 的从头 Harmony + Leiden StratLog2EB 对比清晰阐明了与现代逐态 DE 工具（muscat、dreamlet、Memento [@muscat2020, dreamlet2026, Memento2024]）、"
                "误分校正差异丰度模型（DCATS [@DCATS2023]）及无聚类潜空间 DE（miloDE、LEMUR、MrVI [@miloDE2024, LEMUR2025, MrVI2025]）的估计量互补性：逐态模型回答“基因 g 在哪些共享细胞类型中变化”"
                "（并在主要单臂状态迫使全组织归因弃权时保留 S_shared 谱系特异检出力），而 OpenKit 回答“全组织变化主要由状态内调控、组成偏移还是单臂不可辨识贡献驱动”，可无缝运行于 dreamlet/muscat 上游或无参考 Leiden 聚类之上。"
            ),
            (
                "OOD 可辨识边界、统计学假设与未来方向",
                "六项边界需坦诚说明：（1）球面 OOD 门控无法在数学上区分真正缺失的细胞谱系与建模谱系的极端激活亚态（如 BMMC 初始 T 细胞 42%–43%、E-MTAB CD8 T 13.7% 或 GSE230809 80.7% 联合 OOD）；若极端激活导致细胞跨入病例富集 "
                "OOD_k 亚簇，真实状态内变化可能被重划为 β̂_shift 或 β̂_unident，因此解读前应对各 OOD_k 亚簇进行标志基因核查。（2）线性细胞均值 CP10K 核算（e_d(g) = Σ_k π_{d,k} μ_{d,k}(g)）旨在补充而非替代负二项计数逐态 DE，"
                "存在等细胞加权、极高表达细胞胞内单纯形闭合及跨态抵消特征；精确展开 π_{d,k} = q_pool[k] + (π_{d,k} − q_pool[k]) 表明：相对合并锚点 (q_pool, μ_pool)，逐供者交互项 (π_{d,k} − q_pool[k])(μ_{d,k}(g) − μ_pool[k,g]) "
                "完全位于 Y_d^within（而非 Y_d^shift）内；相对对照锚定经典 KOB 基线 (q_0, μ_0)，组均值交互项 (Δπ)(Δμ) 按臂权重 w_1 = N_1 q_1 / (N_1 q_1 + N_0 q_0) 与 w_0 = 1 − w_1 分别分配至 β̂_shift 与 β̂_within，"
                "在极端不对称扩增与臂不平衡下引发 β̂_within 的调和衰减（补充说明 S1）。命题 2 严格推广至任意供者 WLS（附表 S58，守恒 ≤ 3.84 × 10⁻¹⁵），等权供者 OLS 在 E-MTAB 与 Wilk 上持平或优于按细胞数加权的 WLS [@muscat2020, Squair2021]。"
                "（3）高方差单臂隔离以全组织名义 BH FDR ≤ 0.05 灵敏度换取零不可辨识误报（附图 S6C；附表 S56），且 S_insuff 划分在 36 万次 0.0/0.005 全局零假设置换下均保持 0.00% FDR（附图 S1C；附表 S3）。"
                "（4）基准真值辅以去标记基因、独立分层 OLS Indep_WTop20、已知注入及非循环 NB 计数基准（附表 S59）交叉验证。（5）极端组织偏斜下（尸体髓核 GSE230809），"
                "查询端 40-PC 列标准化（transfer.py:209）与 k_ood ≤ 4 可能诱发角度偏移，而内皮特异标志审计（CDH5/VWF/CLDN5 + PTPRC/CD68）证实 OpenKit 在手术 GSE153066 上准确追踪真实内皮。（6）单队列删组刀切法 95% CI 普遍跨零（表 2），且 n = 11–16 仅适于探索筛查。"
                "未来将扩展稳健协方差、分批次支持检测、自适应 k_ood 及与 dreamlet/muscat 的直接接口。"
            ),
        ],
    ),
    (
        "结论",
        [
            (
                None,
                "OpenKit（openkit-sc）提供了一套快速、纯 CPU 原生的防御性开放集三分解归因框架，在多供者单细胞差异表达中建立了显式可辨识边界——以比例自适应支持隔离单臂状态（S_insuff），"
                "并在图谱缺失与跨平台偏移下分离细胞组成偏移与协变量校正后的状态内转录调控。凭借多簇 OOD 细分、球面 OOD 门控、命题 1–2 精确守恒（兼容供者 WLS 与从头聚类）、Smyth EB 1× IUT "
                "及可切换封闭运行模式，OpenKit 为临床单细胞基因组学提供了可复现的核算层以互补分层逐态差异表达分析。"
            ),
        ],
    ),
    (
        "研究方法",
        [
            (
                "人类队列整理、参考体系与全转录组文库 CP10K 归一化",
                "全部 17 个公开人类单细胞数据集（9 套基准体系 / 10 套测序队列、1,279,832 质控细胞、340 名去重供者；表 1；输入 SHA256 清单见附表 S45）均保留原始整数 UMI 矩阵 "
                "[@Hao2021, LueckenBMMC2021, Arunachalam2020, Wilk2020, Ledergor2018, Liu2021, Binvignat2024, Blum2024, Stephenson2021, Gan2021, Cherif2022, Tu2022, Han2022, Ling2022, Swahn2024, ZhangY2021]："
                "含 7 队列多区室脊柱 IVDD 发现图谱（253,686 细胞：183,344 NP、33,366 AF、36,976 CEP）、外部尸体 NP GSE230809 与手术 NP GSE153066。按全转录组总文库 L_i = Σ_{all g'} C_{i,g'} "
                "计算全库 CP10K 与 ln(1 + CP10K) [@AhlmannEltze2023] 后筛选共享前 3,000 表达基因。"
            ),
            (
                "正交零 RNA 表面蛋白（ADT）参考真值定义",
                "在四套 CITE-seq 基准中（BMMC 134-ADT、GSE155673 纯 39-ADT [去标记基因排除 158 个；Liu 46d 排除 150 个]、GSE164378 纯 54-ADT 与盲态 E-MTAB-10026 纯 192-ADT），"
                "推理阶段零 RNA 特征参与，严格区分纯抗体确定性门控（如 CanonicalGate）与基于多模态作者标签训练的跨中心抗体分类器（如 CrossSite，二者一致率 68.55%；补充说明 S5–S6）。"
            ),
            (
                "五头校准集成、球面 OOD 门控与多簇细分模式（transfer.py & pipeline.py）",
                "严格对应 openkit_sc/transfer.py:87–364 与 pipeline.py（表 5）：筛选 1,200 共享高变基因拟合 G1–G5 五头组盲集成与跨供者温度校准（transfer.py:209 在投影参考 40-PC SVD 后对查询端 40 PC 再次列标准化以对齐跨平台主成分尺度），采用列标准化球面余弦距离 d_cos、稳健尺度 "
                "MAD_ref = max(1.4826 · median|d_cos − m_ref|, 10⁻³) 与锚点重中心化阈值 τ_query = max(q_ref, m_anc + z_ref · max(MAD_anc, MAD_ref)) 执行联合 OOD 判定（enable_anchor_recenter 开关已暴露于 pipeline 与 CLI）。默认 enable_ood = True "
                "在 N_ood ≥ 100 时执行供者和谐化 [@Harmony2019] 多簇细分（≤ 15 PC、k_ood ≤ 4，零细胞删除）；支持 enable_ood = False 封闭模式与 n_ood_clusters = 1 单箱消融。"
            ),
            (
                "命题 1–2 精确三分解守恒、比例自适应支持、供者 WLS 与统计推断（inference.py）",
                "状态 k 进入 S_shared 当且仅当双臂均满足细胞权 ≥ 10.0、臂均值占比 ≥ min_group_prop（默认 0.0；大队列 n_arm ≥ 20 / N_arm ≥ 20,000 细胞推荐 0.005）且 ≥ min(2, n_arm) 供者各贡献 ≥ 2.0 细胞。"
                "基于组盲锚点与公共分母 s_pool(g) = mean_d(e_d(g)) + 0.1 构建逐供者守恒矩阵（命题 1），对任意满秩设计矩阵 X 与正对角供者权阵 W_don（默认 OLS W_don = I；可选 donor_weights WLS）"
                "施加共享投影 P_{X,W} = (X^T W_don X)^+ X^T W_don（命题 2），确保 β̂_total ≡ β̂_shift + β̂_within + β̂_unident 达 IEEE-754 机器精度（OLS ≤ 1.24×10⁻¹⁴，WLS ≤ 3.84×10⁻¹⁵）。"
                "配对差值经 Smyth EB 调节 t（先验自由度 d_0 ∈ [0.1, 100]）[@Smyth2004] 与 Berger 双侧 1× IUT [@Berger1982] 计算 p_dom 并直接输入 BH-FDR [@BH1995]，以并列安全风险–覆盖率（AURC；"
                "inference.py:814–905）[@Geifman2017] 与零调用返回 NaN（标 N/A）规则评估，基准真值标注器位于 inference.py:757–772。"
            ),
            (
                "非循环 NB 基准、已知注入压力测试、从头 Leiden + WLS 审计与可复现归档",
                "非循环 Gamma–Poisson 负二项计数基准（3 重复 × 1,500 基因 × 32 供者，5 情景含单谱系限制性差异表达与 PureNull；附表 S59）与官方 PyDESeq2 0.7.0、edgeR QL（inmoose 0.9.1）、limma、BiocPy singler 0.5.0 与 celltypist 1.7.1 对比，全程使用相关性有效的 Liu–Xie Cauchy ACAT 聚合（combine_acat_omnibus）并结合一阶段守恒门控（apply_openkit_conservation_gate，全基因集合保守 BH-FDR）；E-MTAB 统一规范 3,000 基因面板审计及多模态血小板剔除 TPM4 验证见附表 S60–S61，零删除 66 供者自然骨髓瘤 6 方法及 22 陷阱基因逐一审计见附表 S62。"
                "20 重复已知注入测试（附表 S56）在真实 E-MTAB-10026 协变量与比例下保留 80% 未注入基因并注入 20% 1.45× 状态内变化。附表 S57 扫描 6 种 RNA 架构跨 min_group_prop ∈ "
                "{0.0, 0.002, 0.005, 0.01, 0.02} 的表现。附表 S58 对比供者 WLS 及组盲从头 PCA + Harmony + Leiden 配合 StratLog2EB 与 OpenKit 命题 2 引擎。全部 CPU 方法在统一单线程 BLAS 1/1/1/1 下运行官方包，"
                "配合 RTX 5090 GPU scPoli/scANVI/scAdam [@scArches2022, scPoli2023, scANVI2021, scviTools2022, scAdam2026, SciPy2020]、刀切法 [@EfronStein1981] 及精确双侧配对 Wilcoxon 检验（scipy.stats.wilcoxon, zero_method='wilcox'）评估；统一 openkit-sc v2.3.0 代码包与全部 62 张附表"
                "归档于 GitHub（https://github.com/babarose2023/openkit-sc）及 Zenodo（概念 DOI：https://doi.org/10.5281/zenodo.24688733）。"
            ),
        ],
    ),
    (
        "附加文件",
        [
            (
                None,
                "附加文件 1（Additional_file_1_Supplementary_Information.pdf）：补充说明 S1–S7（含命题 1–2 及 WLS 守恒证明与一阶段守恒门控/Liu–Xie ACAT 理论、五头集成与五随机种子消融、正交 ADT 门控、"
                "脊柱 IVDD 阴性边界及多区室/内皮特异标志审计、盲态 E-MTAB-10026 协议披露、S_insuff 四方法与 min_group_prop 救济、非循环 NB 基准与统一 3,000 基因 E-MTAB/TPM4 审计及零删除骨髓瘤自然发现、附表 S1–S62 指南）及附图 S1–S6。"
            ),
            (
                None,
                "附加文件 2（Additional_file_2_Supplementary_Tables_S1_to_S62.xlsx）：无截断完整 Excel 工作簿，含 README_Index 与全部 62 张完整审计附表（S1–S62，含统一单线程官方 SingleR/CellTypist 总表、附表 S3 36 万次零假设置换、附表 S59 非循环 NB ACAT & 门控两阶段基准、附表 S60 统一 3,000 基因 E-MTAB 官方对比、附表 S61 7/7 ISG 门控恢复与超纯血小板剔除 TPM4 审计，及附表 S62 零删除 66 供者骨髓瘤自然发现）。"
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
                "全部 17 个公开人类单细胞数据集均可通过 GEO、ArrayExpress/BioStudies 及 CZ CELLxGENE 公开获取（完整登录号与 SHA256 清单见附表 S45）。统一 openkit-sc v2.3.0 软件包"
                "（MIT 协议，核心组合 SHA256 = 0cd3c096...）、全部 62 张审计附表、实测 BMMC 与充分统计量数据包、预锁定协议及独立验证脚本均公开归档于 "
                "https://github.com/babarose2023/openkit-sc 及 Zenodo（概念 DOI：https://doi.org/10.5281/zenodo.24688733）。"
            ),
            ("利益冲突", "作者声明不存在任何利益冲突。"),
            ("经费资助", "本研究无外部科研经费资助。"),
            ("作者贡献", "张江提出研究构想、设计 OpenKit 统计方法、开发 openkit-sc 软件包、实施基准测试与验证分析、绘制图表并撰写初稿；董子涵参与队列整理、验证审计与稿件修订；李明参与临床队列阐释、方法学验证与稿件审校。全体作者均审阅并批准终稿。"),
            ("致谢", "感谢复旦大学附属华山医院骨科与深圳大学医学部提供的计算与科研支持，并衷心感谢公开共享人类单细胞与 CITE-seq 队列数据的各研究团队。"),
        ],
    ),
]

_RAW_FIGURE_LEGENDS_ZH = [
    (
        "图 1. OpenKit 架构、S_insuff 隔离机制、三分解实证收益与同模型 2×2 消融。",
        "（A）四阶段 openkit-sc 流程（完整参数见表 5）：参考与查询输入、五头球面 OOD 门控、组盲供者和谐化多簇 OOD 细分与双臂支持划分（S_shared 对 S_insuff），以及协变量校正命题 2 三分解守恒（≤ 1.24×10⁻¹⁴）与 1× IUT 主导检验。"
        "（B）病例独有新发态 S3* 概念示意：强制两分解造成信号泄露，OpenKit 将其隔离于 β̂_unident 并干净弃权。"
        "（C）BMMC CaseOnly_EmergentState（4 项缺失组合）单线程官方基线配对两分解对三分解不可辨识误归因（仅开放集 OpenKit 16.1%→7.0% 与 Simple 1-Bin 17.7%→12.4% 显著下降；附表 S1、S55）。"
        "（D）单线程锁定 BMMC 16 缺失同模型 2×2 消融（单箱 24.6% → 多簇 0.31%；附表 S43）。"
        "（E）Wilk Seq-Well 五随机种子锚点重中心化轨迹（距离 OOD 23.1%→1.8%，单箱 7.5%→4.9%，多簇 1.3%→2.9%；附表 S44）。"
    ),
    (
        "图 2. 人类骨髓（BMMC）跨外折谱系缺失、开放集路由与匹配参考对比。",
        "（A）Fold A 未见供者（n = 4,515）在髓系与 B 谱系缺失下的 UMAP 与实时 OpenKit OOD 标注。"
        "（B）行归一化混淆矩阵（< 4% 单元省略）：缺失 B*（79%）与 Myeloid*（67%，28% HSPC 溢出）路由至 OOD 亚簇，Erythroid/HSPC/NK 保持 85%–93% 对角保真度，转录趋同的初始 CD4/CD8 T（42%–43%）分流至 OOD_2。"
        "（C）跨外折 16 缺失情景 10 种参考锚定方法 FAR@10% 对比（OpenKit Fold A 0.46% / 均值 0.31% 对比官方 SingleR 3.00% / 1.56%、官方 CellTypist 32.92% / 17.23%；附表 S4–S5）。"
        "（D）10%–50% 覆盖风险–覆盖率曲线。"
        "（E）匹配 7 谱系参考（10 组合，零缺失）同尺度对比（OpenKit 以 5.07% 位列全部方法第一，优于 scANVI OpenOOD 5.43%、官方 SingleR 11.00% 与官方 CellTypist 11.50%）。"
    ),
    (
        "图 3. 跨平台 OOD 门控对比、五项跨平台迁移审计、特异性富集与配对刀切法森林图。",
        "（A）Wilk Seq-Well 共享 UMAP 2×2 对比（RefPCA-Uncal 距离门控 73.5% 对 OpenKit 1.65%）。"
        "（B）五项跨平台迁移双指标（距离门控与联合 OOD）审计（附表 S6）。"
        "（C）Wilk 各谱系 OpenKit OOD 富集（全部 4 种未建模谱系居前四，召回 21.2%–62.4%；附表 S7）。"
        "（D）Wilk（n = 13）与 GSE155673（n = 12）留一供者 ΔFAR 10%/20% 覆盖森林图（完整区间见表 2）。"
    ),
    (
        "图 4. 外部队列刀切法审计、正交 39-ADT 基准与 Liu 46 供者 COVID-19 归因。",
        "（A）三项回顾性外部队列（对称每块重跑，含官方 CellTypist 1.7.1）及盲态 E-MTAB-10026（CanonicalGate 与 CrossSite，含 scAdam OpenOOD 与 scAdam 1-Bin；附图 S5–S6、附表 S57）配对 ΔAURC 95% CI 森林图。"
        "（B）GSE155673 纯 39-ADT 去标记基因基准（缺失情景 OpenKit 18.7% 对比无 CD41/CD235a 粗 8 门自然真值）。"
        "（C）Liu 46d 名义 BH FDR ≤ 0.05 经验 FAR 对召回帕累托前沿（全部 15 方法含 GPU scPoli；OpenKit 取得全场最低经验 FAR 10.7%）。"
        "（D）Liu 46d 归因象限图：确认 752 状态内基因（842 总调用），拦阻 238/328（72.6%）PB 假阳性并 100% 排除 8/8 组成主导基因。"
    ),
    (
        "图 5. 九队列人类椎间盘退变临床压力测试（374,508 细胞，54 名供者）。",
        "（A）七队列多区室人类椎间盘发现图谱 UMAP（253,686 细胞：183,344 NP、33,366 AF、36,976 CEP，8 态）。"
        "（B）两段式内皮审计（附表 S35）：上，分组比较原始 PECAM1⁺ 与内皮特异*（PECAM1⁺ & [CDH5|VWF|CLDN5]⁺ & PTPRC⁻）比例（GSE153066 中 60.3% PECAM1⁺ 为 PTPRC⁺ 或 CD68⁺ 白细胞）；下，独立纵轴分离 GSE230809 11 供者等权均值未中心化封闭迁移（88.1%，左）与细胞级 OpenKit 封闭（8.2% / 0.52%）及开放模式（1.15% / 0.43%，右）。"
        "（C）预锁定 GSE230809 阴性复制边界（ΔR 95% CI 跨零低于 +0.10；附表 S31）。"
        "（D）GSE230809 供者 10 年零重叠年龄断层与 ~Deg + Age 混杂不稳定性（804 → 449，0 FDR ≤ 0.05；附表 S36）。"
        "（E）GSE153066（~Deg + Age + Sex）顶部名义基因的命题 2 协变量守恒示意（全基因组 BH FDR = 1.00，均不显著）。"
    ),
    (
        "图 6. 稀疏配对对照、九情景帕累托前沿、纯 CPU 扩展性与部署工作流。",
        "（A）跨化学配对疫苗对照（GSE164378 5' 54-ADT，85 真阳性）：顶部状态栏区隔零调用弃权方法（0 调用，FAR N/A）与下方 0% 基线，虚线示 71.7% 强取下界，PB 触发 44 调用（63.6% FAR；附表 S24）。"
        "（B）九情景平均 FAR@10% 对平均 AURC 帕累托前沿（插图双列报告九情景 12.48% [#1] / 0.3934 与六大独立队列等权 9.46% CPU #1 / 0.3474 [#1]；表 3；附图 S1A、S2）。"
        "（C）拟合后纯 CPU 线性 O(N) 扩展（80k 细胞 4.69 s）与一次性参考拟合插图（表 4；附表 S41–S42）。"
        "（D）openkit_decompose_anndata 实用流程：高覆盖 >92% 选封闭模式（enable_ood = False），缺失/跨平台用开放模式（enable_ood = True），大队列（n_arm ≥ 20）启用 min_group_prop = 0.005，并可串联一阶段守恒门控两阶段计数 DE。"
    ),
    (
        "图 7. OpenKit-Gated 两阶段计数 DE 根除负二项陷阱串漏并驱动零删除骨髓瘤自然发现。",
        "（A）非循环 Gamma–Poisson 负二项计数基准（3 重复 × 1,500 基因 × 32 供者，严格 Liu–Xie Cauchy ACAT 联合；附表 S59）：缺失 2 谱系、单臂新发 S_insuff 及第 5 情景单谱系限制性差异表达（Single-Lin DE）下的经验 FDP 与陷阱标志 FPR（官方流程泛谱系 45%–64% FDP、52%–100% 陷阱误报，单谱系 37%–62% FDP；OpenKit-Gated 在泛谱系保持 0.00% 陷阱误报、在单谱系以 0.24% 陷阱误报救回 42% 召回）。"
        "（B）三类压力情景召回率–FDP 帕累托前沿（插图示完整参考 Gated PyDESeq2 4.06% FDP / 91.9% 召回、单谱系 DE 中 Gated 从 0% 救回至 41.8%–42.0% 及纯零假设 0.00 / 0.33 次调用）。"
        "（C）统一 3,000 基因 E-MTAB-10026 全 21 哨兵基因审计（附表 S61）：OpenKit-Gated 7/7 召回单核 ISG、3/3 召回 S100 并 100% 阻断 6/6 纯组成陷阱与 4/5 混合基因（含 NCR3，R_within = 0.345），同时透明展示通过门控的 MAIT 基因 KLRB1（R_within = 0.724，FDR = 1.04×10⁻⁴）；黄色插图示超纯血小板剔除单核细胞（16,792 细胞）中 TPM4 仍显著内在激活（log2FC = +1.05，FDR = 3.35×10⁻⁸）。"
        "（D）零删除 66 供者多发性骨髓瘤自然发现（附表 S62）：上，全部 6 种流程同台对比纯浆细胞 DE 召回与自然陷阱数（含完整标注的 CellTypist+edgeR 99.8% 召回 / 1/22 陷阱、WholeCohort 99.5% / 3/22、SingleR 与无门控 5/22、OpenKit 3-Way 唯一 0/22 与 OpenKit-Gated 69.7% / 4/22）；下，发现的核心蛋白稳态/氧化磷酸化驱动基因（含一阶段漏检被救回的 RPS19）。"
    ),
]

SECTIONS_ZH = resolve_sections(_RAW_SECTIONS_ZH, CITATION_ORDER)
TABLES_ZH = resolve_tables(_RAW_TABLES_ZH, CITATION_ORDER)
FIGURE_LEGENDS_ZH = resolve_legends(_RAW_FIGURE_LEGENDS_ZH, CITATION_ORDER)
