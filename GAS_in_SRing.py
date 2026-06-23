import pandas as pd
import numpy as np
from scipy.optimize import nnls
import matplotlib.pyplot as plt
import io

def mass_spec_analysis(df):
    """
    对质谱数据进行碎片谱反演，计算H, C, N, O, He, Ar的原子占比。

    Args:
        df (pd.DataFrame): 包含质谱X (m/z) 和 Y (压力，mbar) 数据的DataFrame。

    Returns:
        pd.DataFrame: 包含 H, C, N, O, He, Ar 原子占比的DataFrame。
    """

    # 1. 定义关键质量数和碎片因子
    # 按照你提供的NIST近似值
    # 注意：这里碎片因子矩阵的行是观测到的m/z，列是真实气体
    #       每个元素代表：该气体在对应m/z处产生的信号占该气体总信号的比例
    #       所有气体在此处都假设为100%在各自的母体峰处。
    
    # 定义气体类型及其对应的索引
    gas_types = ['H2', 'He', 'CH4', 'H2O', 'N2', 'CO', 'CO2', 'Ar']
    
    # 定义关键的m/z列表，这些是我们将从实验数据中提取的峰
    # 尽可能包含所有气体的主要峰和重要碎片峰
    m_z_points = [1, 2, 4, 12, 13, 14, 15, 16, 17, 18, 20, 28, 40, 44]
    
    # 构建碎片因子矩阵 M (rows: m/z, cols: gas_types)
    # 矩阵元素 M[i, j] 表示 gas_types[j] 在 m_z_points[i] 处的碎片贡献比例
    M = np.zeros((len(m_z_points), len(gas_types)))

    # H2
    M[m_z_points.index(1), gas_types.index('H2')] = 0.02
    M[m_z_points.index(2), gas_types.index('H2')] = 1.00 # Base peak

    # He
    M[m_z_points.index(4), gas_types.index('He')] = 1.00 # Base peak

    # CH4
    M[m_z_points.index(12), gas_types.index('CH4')] = 0.02
    M[m_z_points.index(13), gas_types.index('CH4')] = 0.08
    M[m_z_points.index(14), gas_types.index('CH4')] = 0.16
    M[m_z_points.index(15), gas_types.index('CH4')] = 0.85
    M[m_z_points.index(16), gas_types.index('CH4')] = 1.00 # Base peak

    # H2O
    M[m_z_points.index(1), gas_types.index('H2O')] = 0.01 # H+ from H2O
    M[m_z_points.index(16), gas_types.index('H2O')] = 0.02
    M[m_z_points.index(17), gas_types.index('H2O')] = 0.21
    M[m_z_points.index(18), gas_types.index('H2O')] = 1.00 # Base peak

    # N2
    M[m_z_points.index(14), gas_types.index('N2')] = 0.07 # N+ from N2
    M[m_z_points.index(28), gas_types.index('N2')] = 1.00 # Base peak

    # CO
    M[m_z_points.index(12), gas_types.index('CO')] = 0.05 # C+ from CO
    M[m_z_points.index(16), gas_types.index('CO')] = 0.02 # O+ from CO
    M[m_z_points.index(28), gas_types.index('CO')] = 1.00 # Base peak

    # CO2
    M[m_z_points.index(12), gas_types.index('CO2')] = 0.06
    M[m_z_points.index(16), gas_types.index('CO2')] = 0.09
    M[m_z_points.index(28), gas_types.index('CO2')] = 0.11
    M[m_z_points.index(44), gas_types.index('CO2')] = 1.00 # Base peak

    # Ar
    M[m_z_points.index(20), gas_types.index('Ar')] = 0.10 # Ar++ (double ionization) or simply noise from the base peak
    M[m_z_points.index(40), gas_types.index('Ar')] = 1.00 # Base peak

    # 2. 提取观测到的峰强度 I_obs
    I_obs = []
    for mz in m_z_points:
        # 寻找m/z点附近的峰值。
        # 考虑到数据可能不是精确整数m/z，取一个小的范围进行平均或找最大值。
        # 这里简单地取最接近mz的那个点的Y值
        
        # 找到X值最接近mz的行
        closest_row = df.iloc[(df['X'] - mz).abs().argsort()[:1]]
        
        # 提取其Y值，如果Y值是负数，则设为0 (物理上压力不能为负)
        intensity = closest_row['Y'].values[0]
        I_obs.append(max(0, intensity))
    
    I_obs = np.array(I_obs)

    # 3. 使用非负最小二乘法 nnls 解方程 M * P_gas = I_obs
    # nnls(A, b) solves ||A x - b||_2 for x >= 0
    # 这里 A 是 M (碎片因子矩阵), b 是 I_obs (观测强度)
    P_gas_raw, rnorm = nnls(M, I_obs)

    # P_gas_raw 包含了各种气体的“等效分压”，但需要进一步处理，
    # 因为M矩阵中基峰强度是1，意味着P_gas_raw是该气体在仪器上的“响应强度”，
    # 并不是真实的分压，但比例是正确的。
    
    # 将结果转换为更容易理解的DataFrame
    gas_pressures_df = pd.DataFrame({'Gas': gas_types, 'Equivalent_Partial_Pressure': P_gas_raw})
    
    print("各气体等效分压 (来自碎片谱反演):")
    print(gas_pressures_df)
    print("\n")

    # 4. 计算H, C, N, O, He, Ar的原子占比
    atomic_contribution = {
        'H': 0, 'C': 0, 'N': 0, 'O': 0, 'He': 0, 'Ar': 0
    }

    # 原子数 (来自每个分子)
    # H2: 2 H
    # He: 1 He
    # CH4: 1 C, 4 H
    # H2O: 2 H, 1 O
    # N2: 2 N
    # CO: 1 C, 1 O
    # CO2: 1 C, 2 O
    # Ar: 1 Ar
    
    for _, row in gas_pressures_df.iterrows():
        gas = row['Gas']
        pressure = row['Equivalent_Partial_Pressure']

        if gas == 'H2':
            atomic_contribution['H'] += 2 * pressure
        elif gas == 'He':
            atomic_contribution['He'] += 1 * pressure
        elif gas == 'CH4':
            atomic_contribution['C'] += 1 * pressure
            atomic_contribution['H'] += 4 * pressure
        elif gas == 'H2O':
            atomic_contribution['H'] += 2 * pressure
            atomic_contribution['O'] += 1 * pressure
        elif gas == 'N2':
            atomic_contribution['N'] += 2 * pressure
        elif gas == 'CO':
            atomic_contribution['C'] += 1 * pressure
            atomic_contribution['O'] += 1 * pressure
        elif gas == 'CO2':
            atomic_contribution['C'] += 1 * pressure
            atomic_contribution['O'] += 2 * pressure
        elif gas == 'Ar':
            atomic_contribution['Ar'] += 1 * pressure

    # 归一化原子占比
    total_atomic_contribution = sum(atomic_contribution.values())
    
    # 避免除以零
    if total_atomic_contribution == 0:
        print("警告: 总原子贡献为零，无法计算占比。可能是所有气体分压都为零。")
        return pd.DataFrame()

    normalized_atomic_quantity = {
        atom: count / total_atomic_contribution 
        for atom, count in atomic_contribution.items()
    }

    atomic_quantity_df = pd.DataFrame(
        list(normalized_atomic_quantity.items()), 
        columns=['Element', 'Quantity of Gas']
    )
    
    # 对Quantity of Gas进行格式化，保留6位小数
    atomic_quantity_df['Quantity of Gas'] = atomic_quantity_df['Quantity of Gas'].map('{:.6f}'.format)

    return atomic_quantity_df

# 假设 df 已经被 pandas 读取，例如：
df = pd.read_csv('GAS_in_SRing.csv')

# 执行分析
result_df = mass_spec_analysis(df)

# 打印结果
print("H, C, N, O, He, Ar 的原子占比:")
print(result_df.to_string(index=False))

# 为了生成类似前端页面的精美呈现，可以使用matplotlib绘制一个图表。
# 这里将生成一个简单的柱状图作为前端展示的一部分。
plt.figure(figsize=(8, 6))
plt.bar(result_df['Element'], result_df['Quantity of Gas'].astype(float), color='skyblue')
plt.xlabel('Element')
plt.ylabel('Quantity of Gas (Atomic Percentage)')
plt.title('Atomic Composition from Mass Spectrometry')
plt.grid(axis='y', linestyle='--')
plt.ylim(0, 1.0) # 确保Y轴从0到1
plt.tight_layout()

# 将图表保存到内存中，以便后续可以作为图像嵌入到前端。
# 这里我们直接显示，在实际前端应用中会保存为图片文件或base64编码。
plt.show()

