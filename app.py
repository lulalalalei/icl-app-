import gradio as gr
import math
import os

def fmt(x):
    return f"{x:.8f}"

# ================== 一些辅助函数：向量散光、K 与屈光度互转 ==================

def negcyl_to_vec(S, C, axis_deg):
    """
    负柱镜形式 S / C × axis（C 为负），Thibos power vector:
    M = S + C/2
    J0 = (-C/2) * cos(2α)
    J45 = (-C/2) * sin(2α)
    轴位 α 用弧度参与三角函数
    """
    alpha = math.radians(axis_deg)
    M = S + C / 2.0
    J0 = (-C / 2.0) * math.cos(2 * alpha)
    J45 = (-C / 2.0) * math.sin(2 * alpha)
    return M, J0, J45


def vec_to_negcyl(M, J0, J45):
    """
    从 M, J0, J45 恢复负柱镜 S / C × axis
    C = -2 * sqrt(J0^2 + J45^2)
    """
    C = -2.0 * math.hypot(J0, J45)

    if abs(C) < 1e-9:
        axis_deg = 0.0
    else:
        cos2a = J0 / (-C / 2.0)
        sin2a = J45 / (-C / 2.0)
        ang = math.degrees(math.atan2(sin2a, cos2a))  # 2α
        axis_deg = (ang / 2.0) % 180.0

    S = M - C / 2.0
    return S, C, axis_deg


def Kpair_to_negcyl(K1_flat, axis_flat, K2_steep, axis_steep):
    """
    K1_flat @ axis_flat（flat，小）
    K2_steep @ axis_steep（steep，大）
    转成等效负柱镜：
    S = K2_steep
    C = K1_flat - K2_steep（负）
    Axis = axis_steep
    """
    S = K2_steep
    C = K1_flat - K2_steep
    axis = axis_steep
    return S, C, axis


def negcyl_to_Kpair(S, C, axis_deg):
    """
    负柱镜 S/C×axis → K1_flat, K2_steep
    """
    axis_steep = axis_deg
    K2_steep = S
    K1_flat = S + C
    axis_flat = (axis_steep + 90.0) % 180.0
    return K1_flat, axis_flat, K2_steep, axis_steep


def apply_SIA_to_K(K1_pre, axisK1_pre, K2_pre, axisK2_pre,
                   S_sia, C_sia, axis_sia):
    """
    用 power vector，把 SIA 作用到术前 K 上，得到术后 K1_post/K2_post。
    """
    S0, C0, axis0 = Kpair_to_negcyl(K1_pre, axisK1_pre, K2_pre, axisK2_pre)
    M0, J0_0, J45_0 = negcyl_to_vec(S0, C0, axis0)

    Ms, J0_s, J45_s = negcyl_to_vec(S_sia, C_sia, axis_sia)

    M1 = M0 + Ms
    J0_1 = J0_0 + J0_s
    J45_1 = J45_0 + J45_s

    S1, C1, axis1 = vec_to_negcyl(M1, J0_1, J45_1)

    K1_post, axisK1_post, K2_post, axisK2_post = negcyl_to_Kpair(S1, C1, axis1)
    return K1_post, axisK1_post, K2_post, axisK2_post


# ================== ICL 公式核心 ==================

def icl_core(A, B, C, D_cornea, E, V_D, F, n_cornea, n_aqueous):
    """
    单子午线核心计算，返回全部中间量 + ICL_power
    """
    G = C - E

    denom1 = 1.0 - D_cornea * F / n_cornea
    H = B - F / denom1

    I = 1.0 / A
    J = I - V_D
    K = n_cornea / (H + 1.0 / J)
    L = K - D_cornea
    M = n_aqueous / (F + n_cornea / L)
    O = n_cornea / H
    P = O - D_cornea
    Q = n_aqueous / (F + n_cornea / P)
    N = M + D_cornea
    R = Q - G
    S_val = N - D_cornea - G
    ICL_power = n_aqueous / S_val - n_aqueous / R

    return {
        "A": A,
        "B": B,
        "G": G,
        "H": H,
        "I": I,
        "J": J,
        "K": K,
        "L": L,
        "M": M,
        "O": O,
        "P": P,
        "Q": Q,
        "N": N,
        "R": R,
        "S": S_val,
        "ICL_power": ICL_power,
    }


def format_single_result(res, title=""):
    prefix = f"{title}\n" if title else ""
    text = (
        f"{prefix}"
        f"A  = {fmt(res['A'])}\n"
        f"B  = {fmt(res['B'])}\n"
        f"----------------------------------\n"
        f"G  = {fmt(res['G'])}\n"
        f"H  = {fmt(res['H'])}\n"
        f"I  = {fmt(res['I'])}\n"
        f"J  = {fmt(res['J'])}\n"
        f"K  = {fmt(res['K'])}\n"
        f"L  = {fmt(res['L'])}\n"
        f"M  = {fmt(res['M'])}\n"
        f"O  = {fmt(res['O'])}\n"
        f"P  = {fmt(res['P'])}\n"
        f"Q  = {fmt(res['Q'])}\n"
        f"N  = {fmt(res['N'])}\n"
        f"R  = {fmt(res['R'])}\n"
        f"S  = {fmt(res['S'])}\n"
        f"----------------------------------\n"
        f"ICL_power = {fmt(res['ICL_power'])} D\n"
    )
    return text


# ========== 接口 1：单子午线 ==========

def compute_icl_power(
    A, B, C, D_cornea, E=0.0005, V_D=0.012,
    F=-5.88, n_cornea=1.376, n_aqueous=1.336
):
    if any(v is None for v in [A, B, C, D_cornea]):
        return "请把 A, B, C（前房深度）, D（角膜厚度）等必填参数填写完整。"
    res = icl_core(A, B, C, D_cornea, E, V_D, F, n_cornea, n_aqueous)
    result = "=== 单子午线计算结果（全部保留 8 位小数） ===\n\n"
    result += format_single_result(res)
    return result


# ========== 接口 2：普通双子午线 ==========

def compute_icl_two_meridians(
    A1, B1, A2, B2,
    C, D_cornea, E=0.0005, V_D=0.012,
    F=-5.88, n_cornea=1.376, n_aqueous=1.336
):
    if any(v is None for v in [A1, B1, A2, B2, C, D_cornea]):
        return "请把 A1, B1, A2, B2 以及 C（前房深度）, D（角膜厚度）等必填参数填写完整。"

    res1 = icl_core(A1, B1, C, D_cornea, E, V_D, F, n_cornea, n_aqueous)
    res2 = icl_core(A2, B2, C, D_cornea, E, V_D, F, n_cornea, n_aqueous)

    out = []
    out.append("=== 双子午线 ICL 计算（不考虑术源性散光） ===\n")

    out.append("------------- 子午线 1 -------------")
    out.append(format_single_result(res1, title="【子午线1 详细步骤】"))

    out.append("\n------------- 子午线 2 -------------")
    out.append(format_single_result(res2, title="【子午线2 详细步骤】"))

    out.append("\n=== 汇总（重点） ===")
    out.append(f"ICL_power_1 = {fmt(res1['ICL_power'])} D （子午线1）")
    out.append(f"ICL_power_2 = {fmt(res2['ICL_power'])} D （子午线2）")

    return "\n".join(out)


# ========== 接口 3：考虑术源性散光（自动 K 换算） ==========

def compute_icl_with_astig_and_SIA(
    S_ref, C_ref, axis_ref,
    K1_pre, axisK1_pre,
    K2_pre, axisK2_pre,
    S_sia, C_sia, axis_sia,
    C, D_cornea, E=0.0005, V_D=0.012,
    F=-5.88, n_cornea=1.376, n_aqueous=1.336
):
    if any(v is None for v in [
        S_ref, C_ref, axis_ref,
        K1_pre, axisK1_pre, K2_pre, axisK2_pre,
        S_sia, C_sia, axis_sia,
        C, D_cornea
    ]):
        return "请把验光、术前 K、SIA 以及 C（前房深度）, D（角膜厚度）等必填参数填写完整。"

    K1_post, axisK1_post, K2_post, axisK2_post = apply_SIA_to_K(
        K1_pre, axisK1_pre, K2_pre, axisK2_pre,
        S_sia, C_sia, axis_sia
    )

    A1 = S_ref
    A2 = S_ref + C_ref

    res1 = icl_core(A1, K1_post, C, D_cornea, E, V_D, F, n_cornea, n_aqueous)
    res2 = icl_core(A2, K2_post, C, D_cornea, E, V_D, F, n_cornea, n_aqueous)

    out = []

    out.append("=== 考虑术源性散光（自动换算 K）的双子午线 ICL 计算 ===\n")
    out.append("【验光（负柱镜）】")
    out.append(f"  S_ref = {fmt(S_ref)} D")
    out.append(f"  C_ref = {fmt(C_ref)} D")
    out.append(f"  Axis_ref = {fmt(axis_ref)}°\n")

    out.append("【术前角膜 K】")
    out.append(f"  K1_pre = {fmt(K1_pre)} D @ {fmt(axisK1_pre)}°  (flat)")
    out.append(f"  K2_pre = {fmt(K2_pre)} D @ {fmt(axisK2_pre)}°  (steep)\n")

    out.append("【术源性散光 SIA（负柱镜，角膜平面）】")
    out.append(f"  S_sia = {fmt(S_sia)} D")
    out.append(f"  C_sia = {fmt(C_sia)} D")
    out.append(f"  Axis_sia = {fmt(axis_sia)}°\n")

    out.append("【术后角膜 K（向量法换算得到）】")
    out.append(f"  K1_post = {fmt(K1_post)} D @ {fmt(axisK1_post)}°  (flat)")
    out.append(f"  K2_post = {fmt(K2_post)} D @ {fmt(axisK2_post)}°  (steep)\n")

    out.append("------------- 子午线 1 -------------")
    out.append(f"子午线1 使用：A1 = S_ref = {fmt(A1)} D,  B1 = K1_post = {fmt(K1_post)} D\n")
    out.append(format_single_result(res1, title="【子午线1 详细步骤】"))

    out.append("\n------------- 子午线 2 -------------")
    out.append(f"子午线2 使用：A2 = S_ref + C_ref = {fmt(A2)} D,  B2 = K2_post = {fmt(K2_post)} D\n")
    out.append(format_single_result(res2, title="【子午线2 详细步骤】"))

    out.append("\n=== 汇总（重点） ===")
    out.append(f"ICL_power_1 = {fmt(res1['ICL_power'])} D （对应子午线1）")
    out.append(f"ICL_power_2 = {fmt(res2['ICL_power'])} D （对应子午线2）")

    return "\n".join(out)


# ================== Gradio 界面 ==================

with gr.Blocks(title="ICL 度数计算器（单/双子午线 + 术源性散光，8位小数）") as demo:
    gr.Markdown(
        "## ICL 度数计算器\n"
        "- Tab1：单子午线计算（手动输入某一子午线的 A 与 B）\n"
        "- Tab2：双子午线计算（A1/B1 + A2/B2，**不考虑术源性散光**）\n"
        "- Tab3：考虑术源性散光（自动向量换算角膜 K，再对两个子午线算 ICL）\n"
        "**注意：C（前房深度）和 D（角膜厚度）为必填，必须根据患者输入。**\n"
        "所有数值输出保留 8 位小数。"
    )

    with gr.Row():
        # 左侧：生物学参数
        with gr.Column(scale=1):
            gr.Markdown("### 生物学参数 / 常量（请务必填写 C 和 D）")
            C = gr.Number(label="C：前房深度（m）", value=None, placeholder="例如 0.003（3 mm）")
            D_cornea = gr.Number(label="D：角膜厚度（m）", value=None, placeholder="例如 0.00055（550 μm）")
            E = gr.Number(label="E：拱高（m）", value=0.0005)
            V_D = gr.Number(label="V_D：镜眼距（m）", value=0.012)
            F = gr.Number(label="F：角膜后表面曲率（D）", value=-5.88)
            n_cornea = gr.Number(label="角膜折射率 n_cornea", value=1.376)
            n_aqueous = gr.Number(label="房水折射率 n_aqueous", value=1.336)

        # 右侧：三个 Tab
        with gr.Column(scale=2):
            with gr.Tabs():
                # ------- Tab 1：单子午线 -------
                with gr.Tab("单子午线计算"):
                    A_single = gr.Number(label="A：该子午线验光结果（D）")
                    B_single = gr.Number(label="B：该子午线角膜总屈光力 / K 值（D）")

                    btn_single = gr.Button("计算单子午线 ICL_power")
                    output_single = gr.Textbox(label="结果", lines=25)

                    btn_single.click(
                        compute_icl_power,
                        inputs=[A_single, B_single, C, D_cornea, E, V_D, F, n_cornea, n_aqueous],
                        outputs=output_single
                    )

                # ------- Tab 2：普通双子午线 -------
                with gr.Tab("双子午线计算（不考虑术源性散光）"):
                    A1 = gr.Number(label="A1：子午线1验光（D）")
                    B1 = gr.Number(label="B1：子午线1角膜总屈光力 / K1（D）")
                    A2 = gr.Number(label="A2：子午线2验光（D）")
                    B2 = gr.Number(label="B2：子午线2角膜总屈光力 / K2（D）")

                    btn_two = gr.Button("计算两个子午线的 ICL_power")
                    output_two = gr.Textbox(label="双子午线结果", lines=30)

                    btn_two.click(
                        compute_icl_two_meridians,
                        inputs=[A1, B1, A2, B2, C, D_cornea, E, V_D, F, n_cornea, n_aqueous],
                        outputs=output_two
                    )

                # ------- Tab 3：考虑术源性散光（自动 K 换算 + 双子午线） -------
                with gr.Tab("考虑术源性散光（自动换算 K）"):
                    gr.Markdown(
                        "**输入格式约定：**\n"
                        "- 验光与 SIA 都用 **负柱镜**：S / C × Axis\n"
                        "- 角膜 K1 为平子午线（屈光力小），K2 为陡子午线（屈光力大）"
                    )

                    # 患者验光
                    S_ref = gr.Number(label="S_ref：球镜（D）", value=-8.0)
                    C_ref = gr.Number(label="C_ref：柱镜（D，负值）", value=-1.0)
                    axis_ref = gr.Number(label="Axis_ref：柱镜轴（°）", value=180.0)

                    # 术前角膜 K
                    K1_pre = gr.Number(label="K1_pre：术前 K1（flat，D）", value=42.0)
                    axisK1_pre = gr.Number(label="K1 轴位（°）", value=180.0)
                    K2_pre = gr.Number(label="K2_pre：术前 K2（steep，D）", value=43.0)
                    axisK2_pre = gr.Number(label="K2 轴位（°）", value=90.0)

                    # 术源性散光 SIA（负柱镜）
                    S_sia = gr.Number(label="S_sia：术源性球镜改变（D）", value=0.5)
                    C_sia = gr.Number(label="C_sia：术源性柱镜（D，负值）", value=-1.0)
                    axis_sia = gr.Number(label="Axis_sia：术源性散光轴位（°）", value=180.0)

                    btn_astig = gr.Button("计算双子午线 ICL（含 K 换算）")
                    output_astig = gr.Textbox(label="双子午线结果（含术源性散光）", lines=40)

                    btn_astig.click(
                        compute_icl_with_astig_and_SIA,
                        inputs=[
                            S_ref, C_ref, axis_ref,
                            K1_pre, axisK1_pre,
                            K2_pre, axisK2_pre,
                            S_sia, C_sia, axis_sia,
                            C, D_cornea, E, V_D, F, n_cornea, n_aqueous
                        ],
                        outputs=output_astig
                    )

if __name__ == "__main__":
    port = int(os.getenv("PORT", 7860))
    demo.launch(server_name="0.0.0.0", server_port=port)
