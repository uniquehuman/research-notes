"""Write results/report_tables.md (English) and results/report_tables_ru.md (Russian): every number quoted in the report, taken from results/*.json.

The report copies these tables; nothing in them is typed by hand.
"""
import json
import pathlib
import re

ROOT = pathlib.Path(__file__).resolve().parents[1]
RES = ROOT / "results"


def load(rel):
    f = RES / rel
    return json.loads(f.read_text()) if f.exists() else None


# English labels: longest Russian phrases first, applied to the finished Russian text
EN = [
    ("- порог ", "- threshold "),
    ("## V0-1. Синтетический поток с седлом (не ОТО)", "## V0-1. Synthetic flow with a saddle (not general relativity)"),
    ("; показатель по времени ухода: ", "; exponent from the departure time: "), ("(ожидается ", "(expected "),
    ("- чувствительность $v/a$ конечными разностями: ", "- sensitivity $v/a$ from finite differences: "),
    ("; по аналитической поверхности второго порядка: ", "; from the analytic second-order surface: "),
    ("; сдвиг медианы ", "; shift of the median "), (", сдвиг среднего ", ", shift of the mean "), (" (в единицах $p$)", " (in units of $p$)"),
    ("прямое интегрирование ансамбля", "direct integration of the ensemble"), ("$\\Phi$ (линейная)", "$\\Phi$ (linear)"),
    ("## V0-2. Сдвиг среднего и сдвиг медианы (Монте-Карло, размерность 6)", "## V0-2. Shift of the mean and shift of the median (Monte Carlo, dimension 6)"),
    ("; формула: среднее ", "; formula: mean "), (", медиана ", ", median "), (" выборок): среднее ", " samples): mean "),
    ("полная первого порядка (сдвиг медианы и асимметрия)", "full first order (shift of the median and asymmetry)"),
    ("со сдвигом среднего", "with the shift of the mean"), ("со сдвигом медианы", "with the shift of the median"),
    ("## V0-3. Оптимум простого гауссова сжатия (не граница)", "## V0-3. Optimum of simple Gaussian squeezing (not a bound)"),
    (": минимум разброса в этом семействе ", ": minimum of the spread in this family "), (" при $r$ = ", " at $r$ = "),
    ("Монте-Карло: минимум по сетке значений $r$ с шагом 0.25: ", "Monte Carlo: minimum over the grid of $r$ with step 0.25: "),
    ("## V0-4. Квантовая игрушка (одна степень свободы, не гравитация)", "## V0-4. Quantum toy model (one degree of freedom, not gravity)"),
    ("| состояние |", "| state |"), ("(лин.)", "(lin.)"), ("{\\rm анс}", "{\\rm ens}"), ("ширина / линейная", "width / linear"),
    ("когерентное", "coherent"), ("сжатое, r = ", "squeezed, r = "),
    ("## C-1. Проверка решателя (скалярное поле, нулевые конусы)", "## C-1. Check of the solver (scalar field, null cones)"),
    ("$\\gamma$ по массам", "$\\gamma$ from masses"), ("$\\gamma$ по $\\max", "$\\gamma$ from $\\max"), ("(подкрит.)", "(subcrit.)"),
    ("Эталон: ", "Reference: "), ("период модуляции", "modulation period"),
    ("Сходимость порога: разности между сетками 400→800 и 800→1600 равны ", "Convergence of the threshold: the differences between the grids 400→800 and 800→1600 are "),
    ("; наблюдаемый порядок ", "; observed order "), ("; экстраполяция Ричардсона (второй порядок) ", "; Richardson extrapolation (second order) "),
    ("Сходимость порога: разность между двумя сетками ", "Convergence of the threshold: difference between the two grids "), ("(относительная ", "(relative "),
    ("Сходимость порога: одна сетка, оценка отсутствует.", "Convergence of the threshold: one grid, no estimate."),
    ("критерий горизонта ", "horizon criterion "), ("внешняя граница ", "outer boundary "), (" вместо ", " instead of "),
    (", шаг сетки как у 400 точек", ", grid step as for 400 points"), (", шаг сетки как у 800 точек", ", grid step as for 800 points"),
    ("## C-1b. Устойчивость порога к параметрам расчёта", "## C-1b. Robustness of the threshold to the parameters of the calculation"),
    ("что изменено", "what was changed"), ("| точек |", "| points |"), ("относительное отличие от опорного", "relative difference from the reference"),
    ("## C-2. Коэффициент ширины порога", "## C-2. Coefficient of the threshold width"), ("шаг базиса $s$", "basis step $s$"),
    ("(положительные частоты по ареальному радиусу)", "(positive frequencies in the areal radius)"), ("(то же, без обрезания выступов в вершине)", "(the same, bumps not truncated at the vertex)"),
    ("(по аффинному параметру)", "(in the affine parameter)"), ("(по опережающему времени)", "(in the advanced time)"),
    ("## C-2b. Точные тождества для ядра отклика", "## C-2b. Exact identities for the response kernel"), ("(точно ", "(exactly "), ("масштаб слагаемых", "scale of the terms"), ("линейная экстраполяция", "linear extrapolation"),
    ("## C-2c. Оценка снизу дробовым шумом", "## C-2c. Lower bound by shot noise"), ("; число квантов в импульсе на пороге ", "; number of quanta in the pulse at the threshold "), ("{\\rm имп}", "{\\rm pulse}"),
    ("- оценка снизу: ", "- lower bound: "), (", то есть ", ", that is, "), ("- измерено: ", "- measured: "), ("; отношение к оценке снизу ", "; ratio to the lower bound "),
    ("## C-3b. Чувствительность $N$ к неточности метода B у края", "## C-3b. Sensitivity of $N$ to the inaccuracy of method B near the edge"), ("$N$ по кривой", "$N$ from the curve"),
    ("$N$ после пересчёта откликов при $r>6.5\\sigma$ по отношениям «бисекция / кривая»", "$N$ after rescaling the responses at $r>6.5\\sigma$ by the ratios bisection / curve"), ("относительное изменение", "relative change"),
    ("## C-3. Ядро отклика: бисекция (метод A) против калибровочной кривой (метод B)", "## C-3. Response kernel: bisection (method A) against the calibration curve (method B)"),
    ("центр выступа", "center of the bump"), ("$K_j$ бисекцией", "$K_j$ by bisection"), ("$K_j$ по кривой", "$K_j$ from the curve"), ("относительная разность", "relative difference"),
    ("## C-4. Сквозная проверка ансамблем с вакуумным шумом", "## C-4. End-to-end check with an ensemble with vacuum noise"), ("| выборок |", "| samples |"), ("разброс $p_*/p_*$ (измерено)", "spread of $p_*/p_*$ (measured)"),
    ("предсказано линейным откликом", "predicted by the linear response"), ("| отношение |", "| ratio |"), ("среднее смещение", "mean offset"), ("| асимметрия |", "| skewness |"), ("Шапиро–Уилк", "Shapiro–Wilk"),
    ("## C-4b. Ансамбль точно на классическом пороге ($p=p_*$)", "## C-4b. Ensemble exactly at the classical threshold ($p=p_*$)"), ("| реализаций |", "| realizations |"), ("коллапсов (доля)", "collapses (fraction)"),
    ("предсказано по ядру для тех же реализаций", "predicted from the kernel for the same realizations"), ("предсказано: гауссово среднее", "predicted: Gaussian mean"), ("предсказано для тех же реализаций", "predicted for the same realizations"), ("(измерено)", "(measured)"),
    (": в наборах, где число коллапсов совпало с предсказанным, упорядоченные списки масс сравнены поэлементно; медиана ", ": in the sets where the number of collapses equals the predicted one, the ordered lists of masses were compared element by element; median of "),
    ("{\\rm изм}", "{\\rm meas}"), ("{\\rm предск}", "{\\rm pred}"), (": исход предсказан по ядру для каждой реализации отдельно; совпало ", ": the outcome was predicted from the kernel for each realization separately; agreement in "),
    (" (медиана отклонения массы ", " (median deviation of the mass "), (": показатель в законе ", ": exponent in the law "), ("(показатель классического закона масс на этой сетке ", "(exponent of the classical mass law on this grid "), ("; шум с $k", "; noise with $k"),
    ("## C-5. Край области влияния", "## C-5. Edge of the domain of influence"),
    ("- световой конус прошлого точки накопления пересекает начальный конус при ", "- the past light cone of the accumulation point crosses the initial cone at "), ("; по метке луча, приходящего в центр в момент $u_*$: ", "; from the label of the ray that reaches the center at $u_*$: "),
    ("- скорость отхода лучей, метод трёх лучей через период метрики ", "- rate at which the rays diverge, three-ray method over one period of the metric "), ("(разброс по начальной точке; при сдвиге $u_*$ на ", "(spread over the starting point; with $u_*$ shifted by "),
    ("- грубая оценка по формуле непрерывной автомодельности ", "- rough estimate from the formula of continuous self-similarity "), (" в мгновенной неподвижной точке ", " at the instantaneous fixed point "),
    (" (усреднение по трём периодам метрики; для дискретно автомодельного решения неточна): ", " (average over three periods of the metric; inaccurate for a discretely self-similar solution): "), (" за период)", " over a period)"), ("; среднее $2m/r$ на конусе ", "; mean $2m/r$ on the cone "),
    ("- показатель спада ядра ", "- decay exponent of the kernel "), (": предсказание по измеренному ", ": prediction from the measured "), ("; подгонка по экстремумам ", "; fit to the extrema of "), (" за импульсом: ", " behind the pulse: "), ("(число экстремумов: ", "(number of extrema: "),
    ("; подгонка не выполнена (мало экстремумов)", "; no fit (too few extrema)"), ("- расстояние между нулями ядра по ", "- distance between the zeros of the kernel in "), (": измерено ", ": measured "), (", предсказано ", ", predicted "),
    ("(нули вблизи самого края лежат в области, где отклик меньше шума измерения)", "(the zeros very close to the edge lie where the response is below the measurement noise)"),
    ("## C-6. Итог", "## C-6. Result"), ("## C-7. Второе семейство", "## C-7. Second family"),
    ("калибровка на пороге Чоптуика, сетка ", "calibration at the Choptuik threshold, grid of "), ("значение по умолчанию: калибровка не найдена", "default value: no calibration found"),
    ("## P-1. ПЧД: масштабы и порядки поправок", "## P-1. Primordial black holes: scales and orders of the corrections"), ("## P-1b. ПЧД: порядки поправок", "## P-1b. Primordial black holes: orders of the corrections"),
    ("ширина порога по амплитуде", "threshold width in amplitude"), ("число заполнения", "occupation number"), ("гауссов хвост: дисперсия", "Gaussian tail: variance"), ("гауссов хвост: сдвиг", "Gaussian tail: shift"),
    ("## P-2. Предел тонкой настройки к порогу (тип II)", "## P-2. Limit of fine tuning to the threshold (type II)"), ("| система (", "| system ("), ("кривизна на $L_q$ в планковских единицах", "curvature at $L_q$ in Planck units"),
    ("$P$(планковский масштаб)", "$P$(Planck scale)"), ("эхо до размытия / до планковского масштаба", "echoes before smearing / before the Planck scale"),
    ("скалярное поле", "scalar field"), ("излучение, ", "radiation, "), ("вакуум (зависит от семейства)", "vacuum (depends on the family)"), (" ($r_s$ Солнца)", " ($r_s$ of the Sun)"),
    ("Монте-Карло", "Monte Carlo"), ("(сетка ", "(grid "), ("; сетка ", "; grid "), ("Сетка ", "Grid "), ("| сетка |", "| grid |"), ("| линейная |", "| linear |"), (" точек)", " points)"),
    (" при $", " at $"), (" из ", " of "), (" и $", " and $"), (" и ", " and "), ("(от ", "(from "), (" до ", " to "),
    ("1 а. е.", "1 au"), (" фм", " fm"), (" мм", " mm"), (" км", " km"), (", кг", ", kg"), (", эВ", ", eV"), (", м |", ", m |"), (", г |", ", g |"), ("$ м (", "$ m ("), ("$ г)", "$ g)"), ("$ г |", "$ g |"), (" м |", " m |"),
]

RU = {"1 fm": "1 фм", "1e-10 m (R_H for M_H ~ 1e20 g)": "$1.5\\cdot10^{-10}$ м ($R_H$ при $M_H\\approx10^{20}$ г)", "1 mm": "1 мм", "1 m": "1 м",
      "3 km (r_s of the Sun)": "3 км ($r_s$ Солнца)", "1 AU": "1 а. е.", "scalar field": "скалярное поле",
      "radiation fluid": "излучение, $p=\\rho/3$", "vacuum, Teukolsky/Nakamura families (family dependent)": "вакуум (зависит от семейства)",
      "1e+19 g": "$10^{19}$ г", "1e+20 g": "$10^{20}$ г"}
SUP = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")
NUM = re.compile(r"(?<![\w.])([+-]?\d+(?:\.\d+)?)e([+-]?\d+)(?!\w)")


def pretty(lines):
    """3.81e-23 -> 3.81·10⁻²³ in tables and bullet lines (code blocks are left alone)."""
    out, code = [], False
    for line in lines:
        if line.startswith("```"):
            code = not code
        if not code and line.startswith(("|", "- ", "Сетка", "Сходимость")):
            def rep(m):
                mant, ex = m.group(1), str(int(m.group(2))).translate(SUP)
                return f"10{ex}" if mant in ("1", "+1") else f"{mant}·10{ex}"
            line = NUM.sub(rep, line)
        out.append(line)
    return out


def main():
    o = []
    v = load("v0_normal_form.json")
    if v:
        sf = v["saddle_flow"]
        o += ["## V0-1. Синтетический поток с седлом (не ОТО)", "",
              f"- порог $p_*$ = {sf['p_star']:.10f}; показатель по времени ухода: {sf['fitted_gamma']:.5f} (ожидается $1/\\kappa$ = {sf['expected_gamma']:.5f})",
              f"- чувствительность $v/a$ конечными разностями: {[round(x, 4) for x in sf['v_over_a_fd']]}; по аналитической поверхности второго порядка: {[round(x, 4) for x in sf['v_over_a_analytic_2nd_order']]}",
              f"- $\\sigma_p$ = {sf['sigma_p']:.5f}; сдвиг медианы {sf['median_shift_in_p']:+.2e}, сдвиг среднего {sf['mean_shift_in_p']:+.2e} (в единицах $p$)", "",
              "| $(p-p_*)/\\sigma_p$ | прямое интегрирование ансамбля | $\\Phi$ (линейная) | со сдвигом медианы |", "|---|---|---|---|"]
        for r in sf["ensemble"]:
            o.append(f"| {r['x']:+.1f} | {r['P_direct']:.4f} ± {r['err']:.4f} | {r['P_linear']:.4f} | {r['P_second_order']:.4f} |")
        so = v["second_order"]
        o += ["", "## V0-2. Сдвиг среднего и сдвиг медианы (Монте-Карло, размерность 6)", "",
              f"- $\\sigma_G$ = {so['sigma_G']:.5f}; формула: среднее {so['mean_shift']:+.3e}, медиана {so['median_shift_formula']:+.3e}",
              f"- Монте-Карло ({so['n_mc']:.0e} выборок): среднее {so['mean_of_fluctuation_mc']:+.3e}, медиана {so['median_of_fluctuation_mc']:+.3e} ± {so['median_mc_err']:.1e}", "",
              "| $\\bar G/\\sigma_G$ | Монте-Карло | линейная | со сдвигом среднего | со сдвигом медианы | полная первого порядка (сдвиг медианы и асимметрия) |", "|---|---|---|---|---|---|"]
        for r in so["table"]:
            full = f"{r['P_first_order']:.5f}" if "P_first_order" in r else "—"
            o.append(f"| {r['gbar_over_sigma']:+.2f} | {r['P_mc']:.5f} ± {r['P_mc_err']:.5f} | {r['P_linear']:.5f} | {r['P_mean_shift']:.5f} | {r['P_median_shift']:.5f} | {full} |")
        sq = v["squeezing"]
        o += ["", "## V0-3. Оптимум простого гауссова сжатия (не граница)", "",
              f"- $\\sigma_0$ = {sq['sig0']}, $b_{{UU}}$ = {sq['b_uu']}: минимум разброса в этом семействе {sq['floor_formula']:.4e} = {sq['floor_formula'] / sq['sig0']:.4f} $\\sigma_0$ при $r$ = {sq['r_opt']:.3f}; "
              f"Монте-Карло: минимум по сетке значений $r$ с шагом 0.25: {min(sq['spread_mc']):.4e}"]
        o += ["", "## V0-4. Квантовая игрушка (одна степень свободы, не гравитация)", "",
              "| состояние | $\\hbar$ | $\\sigma_G$ (лин.) | max\\|$P_Q-P_{\\rm анс}$\\| | max\\|$P_Q-\\Phi$\\| | max\\|$P_{\\rm анс}-\\Phi$\\| | ширина / линейная |", "|---|---|---|---|---|---|---|"]
        for c in v["quantum_toy"]["configs"]:
            name = "когерентное" if c["label"].startswith("coherent") else f"сжатое, r = {c['r']:g}"
            o.append(f"| {name} | {c['hbar']:g} | {c['sigma_G_linear']:.4f} | {c['max_abs_PQ_minus_PTWA']:.2e} | {c['max_abs_PQ_minus_Plin']:.2e} | {c['max_abs_PTWA_minus_Plin']:.2e} | {c['effective_width_over_linear']:.4f} |")

    s = load("choptuik/summary.json")
    if s:
        o += ["", "## C-1. Проверка решателя (скалярное поле, нулевые конусы)", "",
              "| сетка | $p_*$ | $\\gamma$ по массам | $\\gamma$ по $\\max\\lvert h_1\\rvert$ | период модуляции | $\\Delta$ | $\\max 2m/r$ (подкрит.) |", "|---|---|---|---|---|---|---|"]
        for n in s["grids"]:
            sc = s["scaling"].get(str(n), {})
            if "mass" in sc:
                o.append(f"| {n} | {s['p_star'][str(n)]:.13f} | {sc['mass']['gamma']:.4f} ± {sc['mass']['err']:.4f} | {sc['max_h1']['gamma']:.4f} ± {sc['max_h1']['err']:.4f} | "
                         f"{sc['mass']['wiggle_period']:.2f} / {sc['max_h1']['wiggle_period']:.2f} | {sc.get('Delta', float('nan')):.3f} ± {sc.get('Delta_scatter', float('nan')):.3f} | {sc['max_2m_r_subcritical']:.3f} |")
            else:
                o.append(f"| {n} | {s['p_star'][str(n)]:.13f} | — | — | — | — | — |")
        o += ["", f"Эталон: $\\gamma$ = {s['reference']['gamma']}, $\\Delta$ = {s['reference']['Delta']}, период модуляции $\\Delta/2\\gamma$ = {s['expected_wiggle_period']:.2f}.",
              ]
        pc = s.get("p_star_convergence")
        if pc and "observed_order" in pc:
            o.append(f"Сходимость порога: разности между сетками 400→800 и 800→1600 равны {pc['diff_400_800']:+.3e} и {pc['diff_800_1600']:+.3e}; "
                     f"наблюдаемый порядок {pc['observed_order']:.2f}; экстраполяция Ричардсона (второй порядок) $p_*$ = {pc['richardson_2nd_order']:.10f}.")
        elif pc:
            o.append(f"Сходимость порога: разность между двумя сетками {pc['diff']:+.3e} (относительная {pc['rel_diff']:.1e}).")
        else:
            o.append("Сходимость порога: одна сетка, оценка отсутствует.")
        rb = load("choptuik/X_robustness.json")
        if rb:
            ru = {"horizon criterion 2m/r > 0.80": "критерий горизонта $2m/r>0.80$ вместо 0.90", "horizon criterion 2m/r > 0.95": "критерий горизонта $2m/r>0.95$ вместо 0.90",
                  "outer boundary r_max = 12, same spacing as 400 points": "внешняя граница $12\\sigma$ вместо $10\\sigma$, шаг сетки как у 400 точек",
                  "outer boundary r_max = 12, same spacing as 800 points": "внешняя граница $12\\sigma$ вместо $10\\sigma$, шаг сетки как у 800 точек"}
            o += ["", "## C-1b. Устойчивость порога к параметрам расчёта", "",
                  "| что изменено | точек | $p_*$ | относительное отличие от опорного |", "|---|---|---|---|"]
            for r in rb["checks"]:
                o.append(f"| {ru.get(r['label'], r['label'])} | {r['n']} | {r['p_star']:.13f} | {r['rel_diff']:+.1e} |")
        o += ["", "## C-2. Коэффициент ширины порога", "",
              "| сетка | шаг базиса $s$ | $N$ (положительные частоты по ареальному радиусу) | $N$ (то же, без обрезания выступов в вершине) | $N$ (по аффинному параметру) | $N$ (по опережающему времени) | $k_{1/2}\\sigma$ | $k_{99}\\sigma$ |", "|---|---|---|---|---|---|---|---|"]
        for t in s["N_width_table"]:
            adv = f"{t['N_width_advanced_time_state']:.4f}" if t.get("N_width_advanced_time_state") else "—"
            o.append(f"| {t['n']} | {t['s']} | {t['N_width']:.4f} | {t['N_width_fourier_uncut']:.4f} | {t['N_width_affine_state']:.4f} | {adv} | {t['k_half']:.2f} | {t['k_99']:.1f} |")
        if s.get("identities"):
            o += ["", "## C-2b. Точные тождества для ядра отклика", "",
                  "| сетка | шаг базиса $s$ | $\\int K h_1dr$ (точно $-1$) | $\\int K\\,r h_1'dr$ (точно 0) | масштаб слагаемых | $\\int K\\,\\partial_uh\\,dr$ (точно 0) | масштаб слагаемых | $K(0)/\\max\\lvert K\\rvert$, линейная экстраполяция |", "|---|---|---|---|---|---|---|---|"]
            mk = {(t["n"], t["s"]): t["max_abs_K"] for t in s["N_width_table"]}
            for it in s["identities"]:
                kv = it["K_vertex_linear_extrapolation"]
                kvs = f"{kv / mk[(it['n'], it['s'])]:+.1e}" if kv == kv and (it["n"], it["s"]) in mk else "—"
                o.append(f"| {it['n']} | {it['s']} | {it['amplitude']:+.5f} | {it['dilation']:+.1e} | {it['dilation_scale']:.2f} | {it['time_translation']:+.1e} | {it['time_translation_scale']:.1e} | {kvs} |")
        if s.get("shot_noise") and "headline" in s:
            sn, h = s["shot_noise"], s["headline"]
            o += ["", "## C-2c. Оценка снизу дробовым шумом", "",
                  f"- $J=\\int_0^\\infty\\lvert\\tilde h_1\\rvert^2dk/k$ = {sn['J']:.3f} $\\sigma^2$; число квантов в импульсе на пороге $\\bar N=4p_*^2J/\\ell_P^2$ = {sn['quanta_coefficient']:.3f} $(\\sigma_{{\\rm имп}}/\\ell_P)^2$",
                  f"- оценка снизу: $\\sigma_p/p_*\\ge1/(2\\sqrt{{\\bar N}})$, то есть $N\\ge$ {sn['N_bound']:.3f}",
                  f"- измерено: $N$ = {h['N_width']:.3f}; отношение к оценке снизу {h['geometric_factor_over_shot_noise']:.2f}"]
        if s.get("edge_systematic"):
            o += ["", "## C-3b. Чувствительность $N$ к неточности метода B у края", "",
                  "| сетка | $N$ по кривой | $N$ после пересчёта откликов при $r>6.5\\sigma$ по отношениям «бисекция / кривая» | относительное изменение |", "|---|---|---|---|"]
            for n, e in s["edge_systematic"].items():
                o.append(f"| {n} | {e['N_raw']:.4f} | {e['N_with_bisection_ratios_beyond_6.5']:.4f} | {e['rel_change']:+.1e} |")
        o += ["", "## C-3. Ядро отклика: бисекция (метод A) против калибровочной кривой (метод B)", "",
              "| сетка | центр выступа | $K_j$ бисекцией | $K_j$ по кривой | относительная разность |", "|---|---|---|---|---|"]
        for n, rows in s["method_check"].items():
            for r in rows:
                o.append(f"| {n} | {r['centre']:.1f} | {r['K_bisection']:+.5e} | {r['K_curve']:+.5e} | {r['rel_diff']:+.2e} |")
        o += ["", "## C-4. Сквозная проверка ансамблем с вакуумным шумом", "",
              "| сетка | $k_{\\max}\\sigma$ | выборок | разброс $p_*/p_*$ (измерено) | предсказано линейным откликом | отношение | среднее смещение | асимметрия | Шапиро–Уилк $p$ |", "|---|---|---|---|---|---|---|---|---|"]
        for n, rows in s["ensemble"].items():
            if isinstance(rows, list):
                for st in rows:
                    o.append(f"| {n} | {st['kmax']:g} | {st['n_ok']} | {st['std']:.3e} ± {st['std_err']:.1e} | {st['std_predicted']:.3e} | {st['ratio']:.3f} ± {st['std_err'] / st['std_predicted']:.3f} | "
                             f"{st['mean']:+.1e} ± {st['mean_err']:.0e} | {st['skew']:+.2f} | {st['shapiro_p']:.2f} |")
        o += ["", "## C-4b. Ансамбль точно на классическом пороге ($p=p_*$)", "",
              "| сетка | $\\ell_P/\\sigma$ | реализаций | коллапсов (доля) | предсказано по ядру для тех же реализаций | $\\langle M\\rangle/\\sigma$ (измерено) | предсказано: гауссово среднее | отношение | предсказано для тех же реализаций | отношение |", "|---|---|---|---|---|---|---|---|---|---|"]
        for n, t in s.get("threshold_ensemble", {}).items():
            for st in t["sets"]:
                nbp = st.get("n_bh_predicted_for_these_seeds")
                mps = st.get("mean_mass_predicted_for_these_seeds")
                o.append(f"| {n} | {st['lP_over_sigma']:.0e} | {st['n']} | {st['n_bh']} ({st['frac_bh']:.3f} ± {st['frac_err']:.3f}) | {nbp if nbp is not None else '—'} | "
                         f"{st['mean_mass']:.3e} ± {st['mean_mass_err']:.1e} | {st['mean_mass_predicted']:.3e} | {st['ratio']:.2f} | "
                         + (f"{mps:.3e} | {st['ratio_to_seedwise_prediction']:.3f} |" if mps else "— | — |"))
        for n, t in s.get("threshold_ensemble", {}).items():
            srt = [(st["lP_over_sigma"], st["median_abs_ln_mass_ratio_sorted"]) for st in t["sets"] if st.get("median_abs_ln_mass_ratio_sorted") is not None]
            if srt:
                o += ["", f"Сетка {n}: в наборах, где число коллапсов совпало с предсказанным, упорядоченные списки масс сравнены поэлементно; медиана $\\lvert\\ln(M_{{\\rm изм}}/M_{{\\rm предск}})\\rvert$: "
                          + "; ".join(f"{100 * v:.1f} % при $\\ell_P/\\sigma$ = {a:.0e}" for a, v in srt) + "."]
            sw = [(st["lP_over_sigma"], st["outcomes_matching_prediction"], st["n"], st.get("median_abs_ln_mass_ratio_seedwise")) for st in t["sets"] if "outcomes_matching_prediction" in st]
            if sw:
                o += ["", f"Сетка {n}: исход предсказан по ядру для каждой реализации отдельно; совпало " + "; ".join(
                    f"{m_} из {tot} при $\\ell_P/\\sigma$ = {a:.0e}" + (f" (медиана отклонения массы {100 * md:.1f} %)" if md is not None else "") for a, m_, tot, md in sw) + "."]
        for n, t in s.get("threshold_ensemble", {}).items():
            o += ["", f"Сетка {n}: показатель в законе $\\langle M\\rangle\\propto(\\ell_P/\\sigma)^x$: $x$ = {t['exponent']:.3f} ± {t['exponent_err']:.3f} "
                      f"(показатель классического закона масс на этой сетке {t['gamma_mass_law']:.3f}; шум с $k\\le$ {t['kmax']:g}$/\\sigma$)."]
        rm, ed = s["ray_map"], s["edge"]
        o += ["", "## C-5. Край области влияния", "",
              f"- световой конус прошлого точки накопления пересекает начальный конус при $r_{{\\rm lc}}$ = {rm['r_lc']:.2f} ± {rm['r_lc_scatter']:.2f} $\\sigma$ (сетка {rm['n']}; по метке луча, приходящего в центр в момент $u_*$: {rm['r_lc_label_at_u_star']:.2f})",
              f"- скорость отхода лучей, метод трёх лучей через период метрики $\\Delta/2$: $\\lambda_x$ = {rm['lambda_x']:.2f} ± {rm['lambda_x_scatter_over_start']:.2f} (разброс по начальной точке; при сдвиге $u_*$ на $\\mp3\\cdot10^{{-5}}$: {rm['lambda_x_if_u_star_shifted_by_-+3e-5'][0]:.2f} и {rm['lambda_x_if_u_star_shifted_by_-+3e-5'][1]:.2f})"]
        if "lambda_x_from_formula" in rm:
            o.append(f"- грубая оценка по формуле непрерывной автомодельности $2-\\langle g/\\bar g\\rangle$ в мгновенной неподвижной точке $x=\\bar g/2$ (усреднение по трём периодам метрики; для дискретно автомодельного решения неточна): $\\langle g/\\bar g\\rangle$ = {rm['g_over_gbar_on_light_cone_mean']:.3f} "
                     f"(от {rm['g_over_gbar_on_light_cone_min_max'][0]:.2f} до {rm['g_over_gbar_on_light_cone_min_max'][1]:.2f} за период), $\\lambda_x$ = {rm['lambda_x_from_formula']:.2f}; среднее $2m/r$ на конусе {rm['two_m_over_r_on_light_cone_mean']:.2f}")
        lo_, hi_ = (1 / 0.374 - 1) / (rm['lambda_x'] + rm['lambda_x_scatter_over_start']), (1 / 0.374 - 1) / (rm['lambda_x'] - rm['lambda_x_scatter_over_start'])
        o.append(f"- показатель спада ядра $q=(\\kappa-1)/\\lambda_x$: предсказание по измеренному $\\lambda_x$: {ed['q_predicted_three_point']:.1f} (от {lo_:.1f} до {hi_:.1f})"
                 + (f"; подгонка по экстремумам $\\lvert K\\rvert$ за импульсом: {ed['q_fit']:.1f} ± {ed['q_fit_err']:.1f} (число экстремумов: {len(ed['extrema_r'])}; сетка {ed['n']}, $s$ = {ed['s']})" if "q_fit" in ed else "; подгонка не выполнена (мало экстремумов)"))
        if "half_period_ln_measured" in ed:
            o.append(f"- расстояние между нулями ядра по $\\ln(r_{{\\rm lc}}-r)$: измерено {[round(x, 2) for x in ed['half_period_ln_measured']]}, предсказано $\\lambda_x\\Delta/2$ = {rm['lambda_x'] * 3.4453 / 2:.2f} ± {rm['lambda_x_scatter_over_start'] * 3.4453 / 2:.2f} (нули вблизи самого края лежат в области, где отклик меньше шума измерения)")
        if "headline" in s:
            h = s["headline"]
            o += ["", "## C-6. Итог", "", "```json", json.dumps(h, indent=1), "```"]

    for fam in ("choptuik_r10",):
        s2 = load(f"{fam}/summary.json")
        if s2:
            o += ["", f"## C-7. Второе семейство ({fam})", "", "```json", json.dumps({k: s2[k] for k in ("p_star", "N_width_table", "headline") if k in s2}, indent=1), "```"]

    p = load("pbh_estimates.json")
    if p:
        m_ = re.search(r"N = (\d+)", p["N_width_source"])
        src = f"калибровка на пороге Чоптуика, сетка {m_.group(1)} точек" if m_ else "значение по умолчанию: калибровка не найдена"
        o += ["", "## P-1. ПЧД: масштабы и порядки поправок", "", f"$N$ = {p['N_width']:.3f} ({src}).", "",
              "| $M_{\\rm PBH}$ | $r_s$, м | $\\ell_P/r_s$ | $\\epsilon_{\\rm hor}$ | $f$ | $M_H$, г | $R_H$, м | $\\hbar H$, эВ | $\\varepsilon_0=\\ell_P/R_H$ | ширина порога по амплитуде |", "|---|---|---|---|---|---|---|---|---|---|"]
        for k, v_ in p["pbh"].items():
            for c in v_["cases"]:
                o.append(f"| {RU.get(k, k)} | {v_['r_s_m']:.3e} | {v_['lP_over_rs']:.2e} | {v_['eps_hor']:.2e} | {c['f']} | {c['M_H_g']:.2e} | {c['R_H_m']:.2e} | {c['hbar_H_eV']:.2e} | {c['eps0']:.2e} | {c['width_in_delta']:.2e} |")
        o += ["", "## P-1b. ПЧД: порядки поправок", "", "| $M_{\\rm PBH}$ | $f$ | $\\sigma$ | число заполнения $\\bar n$ | $\\Delta\\beta/\\beta$, $\\beta\\propto\\sigma^5$ | $\\beta\\propto\\sigma^{13/2}$ | гауссов хвост: дисперсия | гауссов хвост: сдвиг |", "|---|---|---|---|---|---|---|---|"]
        for k, v_ in p["pbh"].items():
            for c in v_["cases"]:
                for e in c["sigma"]:
                    o.append(f"| {RU.get(k, k)} | {c['f']} | {e['sigma']} | {e['occupation_number']:.1e} | {e['md_sigma5']['variance']:.1e} | {e['md_sigma13_2']['variance']:.1e} | {e['gaussian']['variance']:.1e} | {e['gaussian']['shift']:.1e} |")
        o += ["", "## P-2. Предел тонкой настройки к порогу (тип II)", "",
              "| $L_0$ | система ($\\gamma$) | $L_q$, м | $L_q/\\ell_P$ | $M_q$, кг | кривизна на $L_q$ в планковских единицах | $P$(планковский масштаб) | эхо до размытия / до планковского масштаба |", "|---|---|---|---|---|---|---|---|"]
        for t in p["fine_tuning_limit"]:
            ech = f"{t['echoes_before_smearing_scalar']:.1f} / {t['echoes_to_planck_scalar']:.1f}" if t["echoes_before_smearing_scalar"] else "—"
            o.append(f"| {RU.get(t['L0'], t['L0'])} | {RU.get(t['system'], t['system'])} ({t['gamma']}) | {t['L_q_m']:.2e} | {t['L_q_over_lP']:.1e} | {t['M_q_kg']:.2e} | {t['curvature_at_Lq_in_planck_units']:.1e} | {t['prob_reach_planck_scale']:.1e} | {ech} |")

    o = pretty(o)
    text = "\n".join(o) + "\n"
    github = lambda t: re.sub(r"\$([^$\n]+)\$", r"$`\1`$", t)          # formulas in the form that GitHub renders reliably
    (RES / "report_tables_ru.md").write_text(github(text))
    for ru, en in EN:
        text = text.replace(ru, en)
    (RES / "report_tables.md").write_text(github(text))
    print("wrote results/report_tables.md and report_tables_ru.md,", len(o), "lines")


if __name__ == "__main__":
    main()
