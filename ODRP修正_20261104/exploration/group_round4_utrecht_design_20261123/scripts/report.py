"""Build the Chinese review brief exclusively from the synthetic result tables."""

import csv
from design import ROOT, TABLES


def indexed(name):
    with (TABLES / name).open(encoding="utf-8-sig", newline="") as h:
        rows = list(csv.DictReader(h))
    return {
        (int(r["n_donors"]), float(r["rho"]), float(r["beta_signature"])): r
        for r in rows
    }


def pct(x):
    return f"{100 * float(x):.1f}%"


def signed(v, digits=4):
    return f"{float(v):+.{digits}f}".replace("-", "−")


def main():
    data = indexed("scenario_summary.csv")
    inf = indexed("donor_influence.csv")
    prec = indexed("prediction_precision.csv")
    rows = []
    for beta, rho in [
        (0, 0),
        (0.35, 0),
        (0.35, 0.6),
        (0.35, 0.9),
        (0.7, 0),
        (0.7, 0.6),
        (0.7, 0.9),
    ]:
        a, b = data[18, rho, beta], data[36, rho, beta]
        i, j = inf[18, rho, beta], inf[36, rho, beta]
        correlation = "三档相同" if beta == 0 else f"{rho:.1f}"
        interval = f"{signed(a['delta_q025'], 3)} 至 {signed(a['delta_q975'], 3)}"
        rows.append(
            f"| {beta:.2f} | {correlation} | {pct(a['partial_r2'])} | {signed(a['delta_mean'])}（{interval}） | {pct(a['p_positive'])} / {pct(b['p_positive'])} | {pct(i['p_lose_positive_given_positive'])} / {pct(j['p_lose_positive_given_positive'])} |"
        )
    null = data[18, 0.6, 0]
    null_inf = inf[18, 0.6, 0]
    mid = data[18, 0.6, 0.7]
    mid_inf = inf[18, 0.6, 0.7]
    large_inf = inf[36, 0.6, 0.7]
    mid_prec = prec[18, 0.6, 0.7]
    large_prec = prec[36, 0.6, 0.7]
    large = data[36, 0.6, 0.7]
    with (TABLES / "monte_carlo_probabilities.csv").open(encoding="utf-8-sig") as h:
        null_mc = next(
            r
            for r in csv.DictReader(h)
            if int(r["n_donors"]) == 18
            and float(r["rho"]) == 0.6
            and float(r["beta_signature"]) == 0
            and r["event"] == "CV_positive"
        )
    summary = "\n".join(rows)
    text = f"""# 18 位供者能为培养株级增量检验提供多少信息

**建议把 18 人保留为探索性试点。** 若培养株测量及科学门禁另行放行，可以估计加入签名后留出误差改变多少，列出哪些供者左右这个估计。单次出现正差不足以确认稳定的预测增益，接近零也不足以排除增益。

模拟将周期记为 C，签名记为 S。定义 Δ 为“只用 C 的平均绝对预测误差”减去“加入 S 后的平均绝对预测误差”。Δ 越大，加入签名后预测越准。18 位合成供者共有 19 株，同人两株同时留出，每人等权。Δ 和两模型的绝对误差均以假设的终点残差标准差 1 为单位。每种设定重复 5,000 次。扩大到 36 人 38 株时保留前 18 人，双株供者比例相同。

| 假定签名系数 | C、S 相关 | 签名解释的周期以外方差 | 18 人 Δ 均值（跨模拟 95% 范围） | 正差率，18 / 36 人 | 原本正差中删一人可失去正向，18 / 36 人 |
|---:|---:|---:|---:|---:|---:|
{summary}

**一次正差意味着多少。** 在无增量设定下，18 人仍有 {null["n_positive"]}/5,000 次出现正差，概率的 95% 蒙特卡洛区间为 {pct(null_mc["wilson95_low"])}–{pct(null_mc["wilson95_high"])}。其中 {null_inf["positive_lost_on_deletion"]}/{null["n_positive"]} 次可因删掉一人而失去正向。表中跨模拟范围描述许多假想队列的波动，蒙特卡洛区间只描述 5,000 次模拟对该概率的估计精度。这些频率描述模拟研究出现正差的机会，原方案未设显著性检验。

**供者和变量重叠都能改变判断。** 在系数 0.70、相关 0.60 的设定下，18 人的两模型平均误差为 {float(mid["mean_mae_cycle"]):.3f} 和 {float(mid["mean_mae_cycle_signature"]):.3f}。逐个删人后，取每次研究中最大的绝对变化，其中位数为 {float(mid_inf["median_max_abs_change"]):.3f}，与平均增益 {signed(mid["delta_mean"], 3)} 接近。正差中的 {mid_inf["positive_lost_on_deletion"]}/{mid["n_positive"]} 次失去正向。36 人时相应为 {large_inf["positive_lost_on_deletion"]}/{large["n_positive"]} 次，最大变化的中位数降到 {float(large_inf["median_max_abs_change"]):.3f}。若相关升至 0.90，同样的签名系数只解释周期以外方差的 {pct(data[18, 0.9, 0.7]["partial_r2"])}，18 人出现正差的频率降至 {pct(data[18, 0.9, 0.7]["p_positive"])}。

**对新供者预测增益的估计精度。** 在相关 0.60、系数 0.70 的设定下，用生成分布精确计算同一批留出模型在另一个独立供者上的期望误差改变量。18 人留出估计相对这个参照的均方根误差为 {float(mid_prec["rmse_CV_minus_expected"]):.3f}，36 人为 {float(large_prec["rmse_CV_minus_expected"]):.3f}。如试点获准，应一起交付两模型绝对误差、每位供者的误差差及完整删一人范围。若结果集中在少数供者，优先在独立供者中复核。36 人是设计对照，合适的确认性样本数仍取决于预先约定的实际重要差值。

本轮只生成合成变量和连续终点。假设供者可交换、条件关系线性、输入齐全。真实队列的量表、批次和测量误差仍需按原方案核实。[完整情景](tables/scenario_summary.csv) · [删一人结果](tables/donor_influence.csv) · [概率的分子、分母与区间](tables/monte_carlo_probabilities.csv) · [方案与复跑说明](README.md)
"""
    (ROOT / "模拟简报.md").write_text(text, encoding="utf-8")


if __name__ == "__main__":
    main()
