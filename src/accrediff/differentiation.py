# accrediff/differentiation.py
import pandas as pd # type: ignore
import numpy as np # type: ignore
from dataclasses import dataclass
from typing import Literal, Optional, Tuple, Dict, Callable
import math
from .chemistry import KDCalculator 
#from .utils import power_law
from scipy.optimize import minimize_scalar  # type: ignore

# =========================
# 数据结构
# =========================
@dataclass
class KD_Params:
    Fe_t: float
    Ni_t: float
    Si_t: float        # alpha
    O_L: float       # constant oxygen Loss
    KD_Ni: float
    KD_Si: float
    u: float = 0.0
    m: float = 0.0
    n: float = 0.0

@dataclass
class KD_Result:
    x_: float
    a_: float
    y_: float
    b_: float
    z_: float
    c_: float
    d_: float
    KD_O_: float | None
    residual: float | None
    phase: str = "two_phase"
    iw: float | None = None
    residuals: tuple[float, float, float] | None = None
    lower_bound: float | None = None

#**************************************************************************************************************************************
def Early_pressure(mass, a=112.06, b=0.37):
    """
    计算Early phase impacts equilibrium pressure (Gu et al. 2023)
    :param mass: 质量
    :param a: 参数a
    :param b: 参数b
    :return: equilibrium pressure
    """
    P_emb = a*mass + b 
    return P_emb
#**************************************************************************************************************************************
def power_law(x, a, b):
    """Power law function."""
    return a * (x ** b)
def CMB_pressure(mass, a=136.50, b=0.91):
        """
        Calculate the pressure at the CMB for a given mass.
        
        Parameters:
        mass (float): Mass in Earth masses (ME).
        
        Returns:
        float: Pressure in GPa.
        """
        P = power_law(mass, a, b) 
        return P
#**************************************************************************************************************************************
def equil_pressure(mass, ratio):
    """
    计算平衡压力
    :param mass: 质量
    :param ratio: 比例
    :return: 平衡压力
    """
    P_equil = CMB_pressure(mass) * ratio
    return P_equil
#**************************************************************************************************************************************
def P_to_T(P):
    """Convert pressure in GPa to temperature in Kelvin.Rubie et al. 2015"""
    if P < 24:
        T = 1874 + 55.43*P - 1.74*(P**2) + 0.0193*(P**3)
    else:
        T = 1249 + 58.28*P - 0.395*(P**2) + 0.0011*(P**3)
    return T
#**************************************************************************************************************************************
class EarlyComUpdater:
    """
    Update particle compositions in place on the caller's inventory basis.

    Each species is a direct weighted sum of the endmember columns. With
    mass fractions as weights, supply mol/kg of whole body for every endmember.
    Mg-normalized ratios alone do not specify the molar inventory per kg.
    m_ratio selects the weight columns (zone_ratio or zone). Disabling it
    does not change units or normalize weights.

    This general solver does not apply the Quickstart beta profile or skip
    equilibration of pure CI. Use strict_quickstart.initialize_quickstart
    for that development scenario with original source metadata.
    """
    def __init__(self, df, dict_com, keys_list, m_ratio=True, 
                 KD_oxygen: Literal["Rubie", "Fischer"] = "Rubie"  # 修改：加 Literal 类型注解
                 ):
        self.df = df
        self.dict_com  = dict_com
        self.keys_list = keys_list
        self.m_ratio = m_ratio
        self.KD_oxygen = KD_oxygen
        # 自动获取所有成分类型（如['IW15','IW35']），无需硬编码
        #self.com_types = [k for k in dict_IW.keys() if isinstance(dict_IW[k], dict) and k in df.columns]
        self.com_types = list(dict_com.keys())
        #print(self.com_types)
        self.key_map = {
            'x_': 'FeO',
            'y_': 'NiO',
            'z_': 'SiO2',
            'a_': 'Fe',
            'b_': 'Ni',
            'c_': 'Si',
            'd_': 'O'
        }
        self.update_cols = ['FeO', 'SiO2', 'NiO', 'Fe', 'Ni', 'Si', 'O', 'MgO', 'Al2O3', 'CaO']

    def update_row(self, pid):
        row = self.df[self.df['i'] == pid].iloc[0]
        P, T = row['P'], row['T']
        # 动态读取所有成分类型的摩尔分数
        if self.m_ratio == True:
        # 只选取 ratio 列中，且在 dict_com（dict_IW）中存在的成分类型
            ratio_cols = [col for col in self.df.columns if col.endswith('_ratio') and col.replace('_ratio', '') in self.com_types]
            m_dict = {col.replace('_ratio', ''): row[col] for col in ratio_cols}
        else:
            m_dict = {ctype: row[ctype] for ctype in self.com_types}     
        # 计算 bulk        
        bulk = {k: sum(self.dict_com[ctype][k] * m_dict[ctype] for ctype in self.com_types) for k in self.keys_list}
        #print(f'Particle ID {pid} bulk composition:', bulk)
        Mg_total = bulk['MgO']
        Al_total = bulk['Al2O3']*2  # 转化为 AlO1.5
        Ca_total = bulk['CaO']
        Fe_total = bulk['FeO'] + bulk['Fe']
        Ni_total = bulk['NiO'] + bulk['Ni']
        Si_total = bulk['SiO2'] + bulk['Si']
        O_L = bulk['Fe'] + bulk['Ni'] + 2 * bulk['Si'] - bulk['O']
        # 计算 KD
        kd_calc = KDCalculator()
        KD_Ni = kd_calc.get_KD('Ni', P, T)
        KD_Si = kd_calc.get_KD('Si', P, T)
        KD_O = kd_calc.get_KD('O', P, T)
        # 构建参数
        params_dict = {
            "Fe_t": Fe_total,
            "Ni_t": Ni_total,
            "Si_t": Si_total,
            "O_L": O_L,
            "KD_Ni": KD_Ni,
            "KD_Si": KD_Si,
            "u": Mg_total,
            "m": Al_total,
            "n": Ca_total,
        }
        p0 = KD_Params(**params_dict)
        solver = ForwardKDOSolver(
            p0,
            nonneg='clip',
            enforce_z_box=True,
            enforce_d_nonneg=True,
            KD_oxygen=self.KD_oxygen,
        )
        zero = all(
            not weight or all(self.dict_com[zone][key] == 0 for key in ("Fe", "Ni", "Si", "O"))
            for zone, weight in m_dict.items()
        )
        res = solver.solve_x_for_KD_O(KD_O, conserved_zero=bool(zero))
        self.df.at[row.name, "O_L"] = O_L
        self.df.at[row.name, "conserved_zero"] = zero
        res_dict = vars(res)
        res_dict_new = {self.key_map[k]: v for k, v in res_dict.items() if k in self.key_map}
        res_dict_new['MgO'] = Mg_total
        res_dict_new['Al2O3'] = Al_total/2 # 转化回 Al2O3
        res_dict_new['CaO'] = Ca_total
        row_idx = self.df[self.df['i'] == pid].index[0]
        for col in self.update_cols:
            if col in res_dict_new:
                self.df.at[row_idx, col] = res_dict_new[col]

    def batch_update(self):
        for pid in self.df['i']:
            self.update_row(pid)

#**************************************************************************************************************************************
class ForwardKDOSolver:
    """Fe–Ni–Si–O equilibrium using a dimensionless metal Fe fraction.

    nonneg, enforce_z_box and enforce_d_nonneg are deprecated compatibility
    arguments. Their values remain readable but do not control the solver,
    which always checks physical inventories and never clips a solution.
    Only the Rubie law permits a certified silicate-only result.
    """

    def __init__(
        self,
        params: KD_Params,
        *,
        nonneg: Literal["clip", "softplus", "none"] = "clip",
        enforce_z_box: bool = False,
        enforce_d_nonneg: bool = False,
        KD_oxygen: Literal["Rubie", "Fischer"] = "Rubie"

    ) -> None:
        self.p = params
        self.nonneg: Literal["clip", "softplus", "none"] = nonneg
        self.enforce_z_box = enforce_z_box
        self.enforce_d_nonneg = enforce_d_nonneg
        self.KD_oxygen = KD_oxygen

    def forward_solve(self, x_init: float) -> Dict[str, float]:
        """Reconstruct a physically admissible fixed-FeO trial using scheme C."""
        from .strict_equilibrium import EquilibriumError, _normalized, _trial

        F = self.p.Fe_t
        if not 0 < x_init < F:
            raise EquilibriumError("FeO trial must be inside (0, Fe_total)")
        trial = _trial((F - x_init) / F, _normalized(self.p), x_fraction=x_init / F)
        if not trial or not all(math.isfinite(v) and v >= 0 for v in trial):
            raise EquilibriumError("Infeasible fixed-FeO trial")
        return dict(zip(("x_", "a_", "y_", "b_", "z_", "c_", "d_"),
                        (v * F for v in trial)))

    def compute_KD_O_from_x(self, x_: float) -> Tuple[float, Dict[str, float]]:
        """Evaluate oxygen exchange without flooring the metal inventory."""
        from .strict_equilibrium import _activity

        sol = self.forward_solve(x_)
        p = self.p
        M = math.fsum(sol[k] for k in ("a_", "b_", "c_", "d_"))
        L = math.fsum((sol["x_"], sol["y_"], sol["z_"], p.u, p.m, p.n))
        value = (sol["a_"] / M) * (sol["d_"] / M) / _activity(sol["x_"] / L, self.KD_oxygen)
        return value, sol

    def solve_x_for_KD_O(
        self,
        KD_O_target: float,
        *,
        tol: float = 1e-12,
        max_iter: int = 64,
        grid_N: int = 200,
        conserved_zero: bool = False,
    ) -> KD_Result:
        """Solve and audit the original balances, or raise EquilibriumError.

        grid_N is deprecated and has no effect. max_iter defaults to 64.
        Only pass conserved_zero=True when the upstream ledger proves an
        exact zero. For a certified single phase KD_O_, iw and residual are
        unavailable. Invalid inputs and unverified solves raise EquilibriumError.
        """
        from .strict_equilibrium import solve_strict

        return solve_strict(
            self.p, KD_O_target, conserved_zero=conserved_zero, tol=tol,
            max_iter=max_iter, activity=self.KD_oxygen,
        )


class OLSolver:
    """改进版本：精度参数简化 + 结果缓存 + 递归修复"""
    
    def __init__(
        self,
        base_params: KD_Params,
        KD_O_target: float,
        IW_target: float,
        solver_factory: Callable[[KD_Params], ForwardKDOSolver],
        precision: Literal["fast", "normal", "high"] = "normal",
        outer_tol: Optional[float] = None,
        max_outer_iter: int = 300,
    ):
        """
        Parameters
        ----------
        precision : str
            精度预设级别: "fast", "normal", "high"
        outer_tol : float, optional
            覆盖 precision 预设的外层精度
        """
        self.base_params = base_params
        self.KD_O_target = KD_O_target
        self.IW_target = IW_target
        self.solver_factory = solver_factory
        self.max_outer_iter = max_outer_iter
        
        # ── 精度预设 ──
        precision_presets = {
            "fast": {
                "inner_tol": 1e-6,
                "inner_max_iter": 100,
                "inner_grid_N": 50,
                "outer_tol": 1e-4,
            },
            "normal": {
                "inner_tol": 1e-10,
                "inner_max_iter": 200,
                "inner_grid_N": 200,
                "outer_tol": 1e-6,
            },
            "high": {
                "inner_tol": 1e-14,
                "inner_max_iter": 500,
                "inner_grid_N": 400,
                "outer_tol": 1e-8,
            },
        }
        
        preset = precision_presets[precision]
        self.inner_tol = preset["inner_tol"]
        self.inner_max_iter = preset["inner_max_iter"]
        self.inner_grid_N = preset["inner_grid_N"]
        self.outer_tol = outer_tol if outer_tol is not None else preset["outer_tol"]
        
        # ── 结果缓存 ──
        self._cached_result: Optional[Tuple[Dict, float]] = None
        self._best_residual: float = float('inf')  # ← 追踪最小残差

    def _residual(self, O_L_guess: float) -> float:
        """
        计算残差，并缓存最优解。
        
        ⚠️ 不再在此调用自身！避免无限递归。
        """
        try:
            # ── 创建新参数（使用 dataclass replace 或深拷贝）
            # 假设 KD_Params 是 dataclass
            from copy import deepcopy
            new_params = deepcopy(self.base_params)
            new_params.O_L = O_L_guess
            
            # ── 内层求解
            solver = self.solver_factory(new_params)
            kd_result = solver.solve_x_for_KD_O(
                self.KD_O_target,
                tol=self.inner_tol,
                max_iter=self.inner_max_iter,
                grid_N=self.inner_grid_N,
            )
            res_dict = vars(kd_result) if hasattr(kd_result, '__dict__') else kd_result
            
            # ── 确保 res_dict 是字典类型
            if not isinstance(res_dict, dict):
                # 如果 KD_Result 有转换方法，使用它
                res_dict = vars(res_dict)
            # ── 计算 IW
            IW_model = self._compute_IW(res_dict)
            residual = abs(IW_model - self.IW_target)
            
            # ── 无条件缓存所有计算结果（不做递归比较！）
            if residual < self._best_residual:
                self._best_residual = residual
                self._cached_result = (res_dict, IW_model)
            
            return residual
            
        except RecursionError as e:
            print(f"  ERROR: RecursionError at O_L={O_L_guess}: {e}")
            return 1e6
        except Exception as e:
            print(f"  Warning: residual computation failed at O_L={O_L_guess}: {type(e).__name__}")
            return 1e6

    def _compute_IW(self, res_dict: Dict[str, float]) -> float:
        """
        计算 IW 指标（FeO-Fe 缓冲）。
        
        IW = 2 * log10(X_FeO_sil / X_Fe_met)
        """
        p = self.base_params
        x_ = res_dict.get('x_', 0.0)
        y_ = res_dict.get('y_', 0.0)
        z_ = res_dict.get('z_', 0.0)
        a_ = res_dict.get('a_', 0.0)
        b_ = res_dict.get('b_', 0.0)
        c_ = res_dict.get('c_', 0.0)
        d_ = res_dict.get('d_', 0.0)
        
        # 硅酸盐相和金属相总量
        sil_sum = x_ + y_ + p.u + p.m + p.n + z_
        metal_sum = a_ + b_ + c_ + d_
        
        if sil_sum <= 0 or metal_sum <= 0:
            raise ValueError("IW requires two phases")
        
        X_FeO_sil = x_ / sil_sum
        X_Fe_met = a_ / metal_sum
        
        if X_FeO_sil <= 0 or X_Fe_met <= 0:
            raise ValueError("IW requires FeO and Fe")
        
        import math
        try:
            IW = 2.0 * math.log10(X_FeO_sil / X_Fe_met)
            return IW
        except (ValueError, ZeroDivisionError):
            return 1e10

    def solve(self, O_bounds: Tuple[float, float] = (-10.0, 10.0)) -> Tuple[float, float]:
        """
        求解最优 O_L，使 IW 匹配目标值。
        
        Returns
        -------
        best_O_L : float
            最优的 O_L 值
        min_residual : float
            最小残差
        """
        self._cached_result = None
        self._best_residual = float("inf")
        result = minimize_scalar(
            self._residual,
            bounds=O_bounds,
            method="bounded",
            options={
                "xatol": self.outer_tol,
                "maxiter": self.max_outer_iter
            }
        )
        
        if self._cached_result is None or not result.success:
            raise RuntimeError("No valid inner equilibrium for IW search")
        return result.x, result.fun

    def get_final_result(self) -> Tuple[Dict[str, float], float]:
        """
        获取最优 O_L 下的求解结果。
        
        Returns
        -------
        res_dict : dict
            求解结果 (x_, y_, z_, a_, b_, c_, d_, 等)
        IW_final : float
            最终的 IW 值
            
        Raises
        ------
        RuntimeError
            如果 solve() 尚未被调用或无有效缓存
        """
        if self._cached_result is None:
            raise RuntimeError(
                "No cached result. Call solve() first to compute the optimal O_L. "
                "If solve() was called but failed, check error messages above."
            )
        res_dict, IW_final = self._cached_result
        return res_dict, IW_final
#**************************************************************************************************************************************
class IWCompositionCalculator_v2:
    """
    计算 N-body 模拟快照中每个粒子的 ΔIW 氧逸度缓冲值。

    相比 v1 新增：支持传入 core_data (JSON) 覆盖大质量粒子的矿物成分，
    覆盖后重算 ΔIW。

    Parameters
    ----------
    A_dict            : dict          快照字典，键为时间标签
    C_data            : pd.DataFrame  完整碰撞记录
    snapshot_times    : dict          时间标签 → 快照时间戳
    df_initial        : pd.DataFrame  初始粒子信息（含 'com', 'm_e'）
    i_com_mapping     : dict          粒子索引 → 初始成分类型
    composition_types : list          成分类型列表，例如 ['EF', 'EC', 'OC', 'CI']
    major_items       : list          矿物成分列表，例如 ['FeO', 'MgO', ...]
    dict_Mete         : dict          陨石成分归一化字典
    """

    def __init__(
        self,
        A_dict,
        C_data,
        snapshot_times,
        df_initial,
        i_com_mapping,
        composition_types,
        major_items,
        dict_Mete,
    ):
        self.A_dict            = A_dict
        self.C_data            = C_data
        self.snapshot_times    = snapshot_times
        self.df_initial        = df_initial
        self.i_com_mapping     = i_com_mapping
        self.composition_types = composition_types
        self.major_items       = major_items
        self.dict_Mete         = dict_Mete

    # ── 静态方法：计算 ΔIW ─────────────────────────────────────
    @staticmethod
    def _compute_IW(df_snap_all):
        """
        计算 ΔIW = 2·log10(X_FeO / X_Fe)

        X_FeO : FeO 在硅酸盐相中的摩尔分数
        X_Fe  : Fe  在金属相中的摩尔分数
        """
        X_FeO = df_snap_all['FeO'] / (
            df_snap_all[['MgO', 'CaO', 'FeO', 'NiO', 'SiO2']].sum(axis=1)
            + 2 * df_snap_all['Al2O3']
        )
        X_Fe = df_snap_all['Fe'] / df_snap_all[['Fe', 'Ni', 'Si', 'O']].sum(axis=1)
        return 2 * np.log10(X_FeO / X_Fe)

    # ── 私有方法：粒子分类 ─────────────────────────────────────
    def _classify_particles(self, selected_time):
        """筛选该时刻碰撞记录，并将快照粒子分为碰撞/未碰撞两组。"""
        C_snap           = self.C_data[self.C_data['time'] <= self.snapshot_times[selected_time]]
        collision_id_set = set(C_snap['indexi']) | set(C_snap['indexj'])

        df_snap      = self.A_dict[selected_time][['a', 'e', 'inc', 'm_e']].iloc[2:].copy()
        snap_idx_set = set(df_snap.index)

        for col in self.composition_types:
            df_snap[col] = np.nan

        intersection_list = list(snap_idx_set & collision_id_set)
        original_list     = list(snap_idx_set - collision_id_set)

        return (
            df_snap.loc[intersection_list].copy(),
            df_snap.loc[original_list].copy(),
            C_snap,
        )

    # ── 私有方法：未碰撞粒子继承初始成分 ──────────────────────
    def _fill_original_composition(self, df_snap_original):
        """未碰撞粒子直接从初始状态继承成分。"""
        for idx in df_snap_original.index:
            com_type = self.df_initial.loc[idx, 'com']
            if com_type in self.composition_types:
                df_snap_original.at[idx, com_type] = self.df_initial.loc[idx, 'm_e']
        return df_snap_original

    # ── 私有方法：碰撞粒子追溯前体成分 ───────────────────────
    def _fill_collision_composition(self, df_snap_collision, C_snap):
        from .accretion import CollisionTracer  # ✅ 延迟导入，避免循环
        """利用 CollisionTracer 追溯碰撞历史，按前体成分类型求和。"""
        if df_snap_collision.empty or C_snap.empty:
            return df_snap_collision

        df_c   = C_snap[['time', 'indexi', 'm_ei', 'indexj', 'm_ej']].copy()
        tracer = CollisionTracer(df_c)

        for idx in df_snap_collision.index:
            h = tracer.trace_full_history(idx)

            # ── 处理空历史：粒子参与了碰撞但从未成为幸存产物(product_id)，
            #    无法追溯前体，回退到初始成分 ──────────────────
            if h.empty:
                com_type = self.i_com_mapping.get(idx, None)
                if com_type in self.composition_types:
                    df_snap_collision.at[idx, com_type] = self.df_initial.loc[idx, 'm_e']
                continue

            index_union  = list(set(h['indexi']) | set(h['indexj']))

            union_df = pd.DataFrame([
                {
                    'Index':    index,
                    'Category': self.i_com_mapping.get(index, None),
                    'm_e':      self.df_initial.loc[index, 'm_e']
                                if index in self.df_initial.index else None,
                }
                for index in index_union
            ])

            category_sums = union_df.groupby('Category')['m_e'].sum()
            for com_type in self.composition_types:
                if com_type in category_sums.index:
                    df_snap_collision.at[idx, com_type] = category_sums[com_type]

        return df_snap_collision

    # ── 私有方法：合并、计算 P/T/矿物成分/IW ──────────────────
    def _merge_and_compute(self, df_snap_collision, df_snap_original):
        """合并两组粒子，依次计算成分比例、P、T、矿物成分和 ΔIW。"""
        df_snap_all = (
            pd.concat([df_snap_collision, df_snap_original])
            .sort_values('m_e')
            .reset_index()
        )

        # 填充缺失成分
        for col in self.composition_types:
            df_snap_all[col] = df_snap_all[col].fillna(0)

        # 成分质量比例
        total = df_snap_all[self.composition_types].sum(axis=1).replace(0, np.nan)
        for col in self.composition_types:
            df_snap_all[f'{col}_ratio'] = df_snap_all[col] / total

        # 压力 & 温度
        df_snap_all['P'] = Early_pressure(df_snap_all['m_e'])
        df_snap_all['T'] = df_snap_all['P'].apply(P_to_T)

        # 矿物成分更新
        for col in self.major_items:
            df_snap_all[col] = np.nan
        updater = EarlyComUpdater(df_snap_all, self.dict_Mete, self.major_items)
        updater.batch_update()

        # ΔIW
        df_snap_all['IW'] = self._compute_IW(df_snap_all)

        return df_snap_all

    # ── 私有方法：用 JSON 核形成数据覆盖矿物成分 ──────────────
    def _override_with_json_data(self, df_snap_all, selected_time, core_data):
        """
        将 core_data (JSON) 中的矿物成分覆盖到 df_snap_all 对应粒子，并重算 ΔIW。

        策略：
          1. 展开所有记录 → DataFrame，保留含完整矿物字段的行
          2. 按 Time 升序排列，筛选 Time ≤ t_snap
          3. 每个 target_id 取 Time 最近（最大）的记录
          4. 按 target_id 匹配 df_snap_all['index'] 完成覆盖
          5. 重算 ΔIW

        Parameters
        ----------
        df_snap_all   : pd.DataFrame  _merge_and_compute 输出的粒子表
        selected_time : str           时间标签，例如 '5.0 Myr'
        core_data     : dict          由 JSON 加载的核形成数据
        """
        t_snap_yr       = self.snapshot_times[selected_time]
        t_snap_Myr = t_snap_yr / 1e6
        mineral_cols = ['MgO', 'Al2O3', 'CaO', 'FeO', 'NiO', 'SiO2', 'Fe', 'Ni', 'Si', 'O']

        # ── Step1: 展开 JSON → DataFrame，过滤不完整记录 ────────
        rows = []
        for records in core_data.values():
            for r in records:
                if 'target_id' in r and 'MgO' in r:
                    rows.append(r)

        if not rows:
            print("  ⚠ core_data 中无完整矿物记录，跳过覆盖")
            return df_snap_all

        df_json = pd.DataFrame(rows).sort_values('Time')

        # ── Step2: 筛选 Time ≤ t_snap ───────────────────────────
        df_valid = df_json[df_json['Time'] <= t_snap_Myr]

        if df_valid.empty:
            print(f"  ⚠ t_snap={t_snap_Myr:.1f} Myr 之前无可用记录，跳过覆盖")
            return df_snap_all

        # ── Step3: 每个 target_id 取 Time 最大的记录 ────────────
        df_latest = (
            df_valid
            .sort_values('Time')
            .groupby('target_id', as_index=False)
            .last()
        )

        # ── Step4: 覆盖 df_snap_all 对应粒子的矿物成分 ──────────
        n_updated = 0
        for _, row in df_latest.iterrows():
            pid  = int(row['target_id'])
            mask = df_snap_all['i'] == pid
            if not mask.any():
                continue
            for col in mineral_cols:
                if col in row and pd.notna(row[col]):
                    df_snap_all.loc[mask, col] = row[col]
            n_updated += 1

        # ── Step5: 重算 ΔIW ─────────────────────────────────────
        df_snap_all['IW'] = self._compute_IW(df_snap_all)
        print(f"  ✓ JSON 覆盖: {n_updated} 个粒子更新完成 (t_snap={t_snap_Myr:.1f} Myr)")

        return df_snap_all

    # ── 公开方法：主入口 ───────────────────────────────────────
    def compute(self, selected_time, core_data=None):
        """
        计算指定时刻每个粒子的成分组成、P、T 和 ΔIW。

        Parameters
        ----------
        selected_time : str           时间标签，例如 '5.0 Myr'
        core_data     : dict | None   由 JSON 加载的核形成数据；
                                      传入则用其覆盖矿物成分，None 则跳过

        Returns
        -------
        pd.DataFrame  包含成分比例、P、T、IW 等列
        """
        df_collision, df_original, C_snap = self._classify_particles(selected_time)
        df_original  = self._fill_original_composition(df_original)
        df_collision = self._fill_collision_composition(df_collision, C_snap)
        df_snap_all  = self._merge_and_compute(df_collision, df_original)

        if core_data is not None:
            df_snap_all = self._override_with_json_data(df_snap_all, selected_time, core_data)

        return df_snap_all
