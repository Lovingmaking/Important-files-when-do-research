# Flux最大化问题的完整数学推导

## 第一部分：问题定义

### 1.1 物理问题

求解稳态热传导问题：

**状态方程（Primal Problem）：**

$$
\begin{cases}
-\nabla \cdot (\kappa(x) \nabla u(x)) = 0 & \text{in } \Omega = [0,1] \times [0,1] \\
u = -10 & \text{on } \Gamma_L \text{ (左边界)} \\
u = +10 & \text{on } \Gamma_R \text{ (右边界)} \\
\frac{\partial u}{\partial n} = 0 & \text{on } \Gamma_N = \Gamma_T \cup \Gamma_B \text{ (上下边界，Neumann)}
\end{cases}
$$

其中：
- $\kappa(x)$ 是热导率场（设计变量）
- $u(x)$ 是温度场（状态变量）
- $\Omega$ 是求解域
- $\Gamma_L, \Gamma_R, \Gamma_T, \Gamma_B$ 分别是左、右、上、下边界

**弱形式：**

找 $u \in V = \{v \in H^1(\Omega) : v|_{\Gamma_L} = -10, v|_{\Gamma_R} = +10\}$，使得：

$$
a(u, v) := \int_\Omega \kappa \nabla u \cdot \nabla v \, d\Omega = 0, \quad \forall v \in V_0 = \{v \in H^1(\Omega) : v|_{\Gamma_L \cup \Gamma_R} = 0\}
$$

### 1.2 优化问题

**目标函数：**

最大化通过右边界的热通量，同时惩罚Neumann边界的泄漏：

$$
J(\kappa) = \underbrace{\int_{\Gamma_R} \kappa \frac{\partial u}{\partial n} \, ds}_{\text{主要目标：右边界flux}} - \underbrace{\frac{\gamma}{2} \int_{\Gamma_N} \left(\frac{\partial u}{\partial n}\right)^2 ds}_{\text{惩罚项：Neumann边界泄漏}}
$$

其中：
- $\gamma \geq 0$ 是惩罚系数
- $\frac{\partial u}{\partial n} = \nabla u \cdot \mathbf{n}$，$\mathbf{n}$ 是外法向量

**优化问题：**

$$
\begin{aligned}
& \max_{\kappa} \quad J(\kappa) \\
& \text{s.t.} \quad -\nabla \cdot (\kappa \nabla u) = 0 \text{ in } \Omega \\
& \phantom{\text{s.t.}} \quad \text{边界条件} \\
& \phantom{\text{s.t.}} \quad \int_\Omega \chi_{\{\kappa = \beta\}} \, d\Omega \leq V_{\max} \quad \text{(体积约束)}
\end{aligned}
$$

---

## 第二部分：伴随方法推导

### 2.1 为什么需要伴随方法？

我们要计算：

$$
\frac{dJ}{d\kappa}
$$

但 $J$ 依赖于 $u$，而 $u$ 又依赖于 $\kappa$（通过PDE）。直接计算需要：

$$
\frac{dJ}{d\kappa} = \frac{\partial J}{\partial \kappa} + \frac{\partial J}{\partial u} \cdot \frac{du}{d\kappa}
$$

其中 $\frac{du}{d\kappa}$ 非常难算（需要对PDE求解器求导）。

**伴随方法的思路：** 引入辅助变量（伴随变量）$p$，使得我们可以避免计算 $\frac{du}{d\kappa}$。

### 2.2 Lagrangian方法

定义增广Lagrangian：

$$
\mathcal{L}(u, p, \kappa) = J(\kappa) + \int_\Omega p \cdot \left[-\nabla \cdot (\kappa \nabla u)\right] d\Omega
$$

其中 $p$ 是Lagrange乘子（伴随变量）。

**分部积分：**

$$
\int_\Omega p \cdot [-\nabla \cdot (\kappa \nabla u)] d\Omega = \int_\Omega \kappa \nabla u \cdot \nabla p \, d\Omega - \int_{\partial\Omega} p \kappa \frac{\partial u}{\partial n} ds
$$

所以：

$$
\mathcal{L} = J(\kappa) + \int_\Omega \kappa \nabla u \cdot \nabla p \, d\Omega - \int_{\partial\Omega} p \kappa \frac{\partial u}{\partial n} ds
$$

展开 $J(\kappa)$：

$$
\mathcal{L} = \int_{\Gamma_R} \kappa \frac{\partial u}{\partial n} ds - \frac{\gamma}{2} \int_{\Gamma_N} \left(\frac{\partial u}{\partial n}\right)^2 ds + \int_\Omega \kappa \nabla u \cdot \nabla p \, d\Omega - \int_{\partial\Omega} p \kappa \frac{\partial u}{\partial n} ds
$$

### 2.3 对 $u$ 求变分

设 $u$ 有小扰动 $\delta u$（满足齐次边界条件：$\delta u|_{\Gamma_L \cup \Gamma_R} = 0$）。

计算 $\mathcal{L}$ 对 $u$ 的变分：

$$
\delta \mathcal{L} = \frac{\partial \mathcal{L}}{\partial u}[\delta u]
$$

**逐项计算：**

**（1）右边界flux项：**

$$
\delta \left[\int_{\Gamma_R} \kappa \frac{\partial u}{\partial n} ds\right] = \int_{\Gamma_R} \kappa \frac{\partial (\delta u)}{\partial n} ds
$$

**（2）Neumann惩罚项：**

$$
\delta \left[-\frac{\gamma}{2} \int_{\Gamma_N} \left(\frac{\partial u}{\partial n}\right)^2 ds\right] = -\gamma \int_{\Gamma_N} \frac{\partial u}{\partial n} \frac{\partial (\delta u)}{\partial n} ds
$$

**（3）体积分项：**

$$
\delta \left[\int_\Omega \kappa \nabla u \cdot \nabla p \, d\Omega\right] = \int_\Omega \kappa \nabla (\delta u) \cdot \nabla p \, d\Omega
$$

对这一项分部积分：

$$
\int_\Omega \kappa \nabla (\delta u) \cdot \nabla p \, d\Omega = -\int_\Omega [\nabla \cdot (\kappa \nabla p)] \delta u \, d\Omega + \int_{\partial\Omega} \kappa \frac{\partial p}{\partial n} \delta u \, ds
$$

因为 $\delta u|_{\Gamma_L \cup \Gamma_R} = 0$，边界积分只在 $\Gamma_N$ 上有贡献：

$$
= -\int_\Omega [\nabla \cdot (\kappa \nabla p)] \delta u \, d\Omega + \int_{\Gamma_N} \kappa \frac{\partial p}{\partial n} \delta u \, ds
$$

**（4）边界积分项：**

$$
\delta \left[-\int_{\partial\Omega} p \kappa \frac{\partial u}{\partial n} ds\right] = -\int_{\partial\Omega} p \kappa \frac{\partial (\delta u)}{\partial n} ds
$$

在 $\Gamma_L \cup \Gamma_R$ 上，$\delta u = 0$，所以：

$$
= -\int_{\Gamma_N} p \kappa \frac{\partial (\delta u)}{\partial n} ds
$$

### 2.4 合并变分

$$
\begin{aligned}
\frac{\partial \mathcal{L}}{\partial u}[\delta u] &= \int_{\Gamma_R} \kappa \frac{\partial (\delta u)}{\partial n} ds - \gamma \int_{\Gamma_N} \frac{\partial u}{\partial n} \frac{\partial (\delta u)}{\partial n} ds \\
&\quad - \int_\Omega [\nabla \cdot (\kappa \nabla p)] \delta u \, d\Omega + \int_{\Gamma_N} \kappa \frac{\partial p}{\partial n} \delta u \, ds \\
&\quad - \int_{\Gamma_N} p \kappa \frac{\partial (\delta u)}{\partial n} ds
\end{aligned}
$$

整理边界项（$\Gamma_N$ 上）：

- 涉及 $\delta u$ 的项：$\int_{\Gamma_N} \kappa \frac{\partial p}{\partial n} \delta u \, ds$
- 涉及 $\frac{\partial (\delta u)}{\partial n}$ 的项：
  $$
  \int_{\Gamma_R} \kappa \frac{\partial (\delta u)}{\partial n} ds - \gamma \int_{\Gamma_N} \frac{\partial u}{\partial n} \frac{\partial (\delta u)}{\partial n} ds - \int_{\Gamma_N} p \kappa \frac{\partial (\delta u)}{\partial n} ds
  $$

### 2.5 伴随方程

要使 $\frac{\partial \mathcal{L}}{\partial u}[\delta u] = 0$ 对所有 $\delta u$ 成立：

**（1）体积项为0：**

$$
-\nabla \cdot (\kappa \nabla p) = 0 \quad \text{in } \Omega
$$

**（2）边界项为0：**

在 $\Gamma_N$ 上，$\delta u$ 和 $\frac{\partial (\delta u)}{\partial n}$ 都是自由的，所以它们的系数必须都为0。

但这里有个问题：我们有两类变量（$\delta u$ 和 $\frac{\partial (\delta u)}{\partial n}$），它们不是独立的！

**简化处理（弱形式）：**

实际上，在弱形式中，我们不需要显式处理所有边界条件。我们直接要求：

$$
\int_\Omega \kappa \nabla p \cdot \nabla q \, d\Omega = -\frac{\partial J}{\partial u}[q]
$$

其中右端是目标函数对 $u$ 的Fréchet导数。

### 2.6 计算目标函数的Fréchet导数

$$
J(u) = \int_{\Gamma_R} \kappa \frac{\partial u}{\partial n} ds - \frac{\gamma}{2} \int_{\Gamma_N} \left(\frac{\partial u}{\partial n}\right)^2 ds
$$

对 $u$ 求导（方向为 $q$）：

$$
\frac{\partial J}{\partial u}[q] = \int_{\Gamma_R} \kappa \frac{\partial q}{\partial n} ds - \gamma \int_{\Gamma_N} \frac{\partial u}{\partial n} \frac{\partial q}{\partial n} ds
$$

**注意：** 我们要**最大化** $J$，相当于**最小化** $-J$。

对于最小化问题，伴随方程的右端是 $-\frac{\partial J}{\partial u}[q]$（负号）。

所以对于**最大化** $J$（即最小化 $-J$），伴随方程是：

$$
\int_\Omega \kappa \nabla p \cdot \nabla q \, d\Omega = -\frac{\partial J}{\partial u}[q]
$$

即：

$$
\int_\Omega \kappa \nabla p \cdot \nabla q \, d\Omega = -\int_{\Gamma_R} \kappa \frac{\partial q}{\partial n} ds + \gamma \int_{\Gamma_N} \frac{\partial u}{\partial n} \frac{\partial q}{\partial n} ds
$$

### 2.7 边界条件

在左边界 $\Gamma_L$ 上，我们固定 $p = 0$（一种选择，为了唯一性）。

在右边界 $\Gamma_R$ 上，边界条件通过弱形式的右端项自然满足（不需要显式指定）。

---

## 第三部分：FreeFEM实现

### 3.1 Primal问题

```freefem
problem primal(u,q,solver=UMFPACK) = 
    int2d(Th)(kcell*(dx(u)*dx(q)+dy(u)*dy(q)))
    + on(lblLft, u=-10)
    + on(lblRgt, u=10);
```

这对应弱形式：

$$
\int_\Omega \kappa \nabla u \cdot \nabla q \, d\Omega = 0
$$

### 3.2 Adjoint问题

```freefem
problem adjoint(p,q,solver=UMFPACK) =
    int2d(Th)(kcell*(dx(p)*dx(q)+dy(p)*dy(q)))
    - int1d(Th,lblRgt)(kcell*q)
    - gammaNeumann * int1d(Th,lblTop,lblBot)((dx(u)*N.x + dy(u)*N.y)*q)
    + on(lblLft,p=0);
```

这对应弱形式：

$$
\int_\Omega \kappa \nabla p \cdot \nabla q \, d\Omega = -\int_{\Gamma_R} \kappa q \, ds + \gamma \int_{\Gamma_N} \frac{\partial u}{\partial n} q \, ds
$$

**关键点：**
1. 右端第一项是 **负号**（因为我们最大化 $J$）
2. 右端第二项是 **负号**（在FreeFEM中，因为 `-gammaNeumann`）
3. **只在左边界固定 $p=0$**，右边界自由

---

## 第四部分：拓扑导数

### 4.1 拓扑导数的定义

考虑在位置 $x_0$ 处插入一个小圆形包含物（半径 $\varepsilon$），材料从 $\alpha$ 变为 $\beta$。

目标函数的变化为：

$$
J(\kappa_\varepsilon) - J(\kappa_0) = \varepsilon^d \, DT(x_0) + o(\varepsilon^d)
$$

其中：
- $d$ 是空间维度（2D中 $d=2$）
- $DT(x_0)$ 是拓扑导数

### 4.2 拓扑导数公式

对于一般的目标函数 $J$ 和状态方程，拓扑导数为：

$$
DT(x) = -\pi R^2 \left[ A \nabla u(x) \cdot \nabla p(x) - R(x) \right]
$$

其中：
- $R$ 是几何半径（这里用 $\varepsilon$）
- $A = \frac{\beta - \alpha}{\beta + \alpha}$ 是Polarization tensor的迹
- $R(x)$ 是残差项（对于flux最大化，$R(x) = 0$）

**但要注意符号约定！**

### 4.3 符号约定

拓扑导数的定义和符号取决于：

1. **目标函数的定义：** 最小化还是最大化
2. **拓扑变化的定义：** 插入包含物还是挖洞

在我们的问题中：
- 我们要**最大化** $J$
- 我们**插入**高导热材料（从 $\alpha$ 变为 $\beta$）

对于**最大化**问题，拓扑导数的选择准则是：

- $DT(x) < 0$：在 $x$ 处插入材料会**增加** $J$（好！）
- $DT(x) > 0$：在 $x$ 处插入材料会**减少** $J$（不好）

### 4.4 推导符号

从Lagrangian的二阶变分，可以得到：

对于**最小化** $J_{\min}$：

$$
DT_{\min}(x) = +2\pi R^2 \cdot A \nabla u(x) \cdot \nabla p(x)
$$

对于**最大化** $J = -J_{\min}$：

$$
DT_{\max}(x) = -DT_{\min}(x) = -2\pi R^2 \cdot A \nabla u(x) \cdot \nabla p(x)
$$

**所以，对于最大化问题，公式前面有负号！**

---

## 第五部分：FreeFEM中的拓扑导数

```freefem
real A = (beta - alpha) / (beta + alpha);
gradP = A * (dx(u)*dx(p) + dy(u)*dy(p));
DTcell = -2*pi*R2 * gradP;  // 负号！用于最大化
```

**验证：**

1. 在中心位置（$x = 0.5, y = 0.5$）：
   - $\nabla u \approx (20, 0)$（温度从左到右增加）
   - $\nabla p \approx (1, 0)$（伴随场也从左到右增加）
   - $\nabla u \cdot \nabla p \approx 20 > 0$

2. 计算 $DT$：
   $$
   DT = -2\pi R^2 \cdot \frac{9}{11} \cdot 20 < 0
   $$

3. $DT < 0$，所以在中心插入材料会**增加** $J$！✓

---

## 第六部分：优化算法

### 6.1 选择准则

在每次迭代中：

1. 计算拓扑导数 $DT(x)$ 在所有位置
2. 找到 $DT(x)$ **最负**的位置（最有利于改善目标）
3. 在那里插入一个capsule（小区域的 $\beta$ 材料）
4. 重复，直到体积约束满足或收敛

### 6.2 Epsilon-band策略

为了加速，每次不只插入一个capsule，而是选择所有 $DT$ 在某个范围内的位置：

$$
\{x : DT_{\min} \leq DT(x) \leq DT_{\min} + \varepsilon\}
$$

其中 $\varepsilon$ 是带宽，自适应调整。

---

## 第七部分：完整公式总结

### Primal（状态方程）

$$
\begin{cases}
-\nabla \cdot (\kappa \nabla u) = 0 & \text{in } \Omega \\
u = -10 & \text{on } \Gamma_L \\
u = +10 & \text{on } \Gamma_R \\
\frac{\partial u}{\partial n} = 0 & \text{on } \Gamma_N
\end{cases}
$$

**弱形式：**

$$
\int_\Omega \kappa \nabla u \cdot \nabla q \, d\Omega = 0, \quad \forall q \in V_0
$$

### Adjoint（伴随方程）

$$
\begin{cases}
-\nabla \cdot (\kappa \nabla p) = 0 & \text{in } \Omega \\
p = 0 & \text{on } \Gamma_L
\end{cases}
$$

**弱形式：**

$$
\int_\Omega \kappa \nabla p \cdot \nabla q \, d\Omega = -\int_{\Gamma_R} \kappa q \, ds + \gamma \int_{\Gamma_N} \frac{\partial u}{\partial n} q \, ds
$$

### 目标函数

$$
J(\kappa) = \int_{\Gamma_R} \kappa \frac{\partial u}{\partial n} ds - \frac{\gamma}{2} \int_{\Gamma_N} \left(\frac{\partial u}{\partial n}\right)^2 ds
$$

### 拓扑导数

$$
DT(x) = -2\pi R^2 \cdot \frac{\beta - \alpha}{\beta + \alpha} \cdot \nabla u(x) \cdot \nabla p(x)
$$

**选择准则：** 在 $DT(x) < 0$ 且 $|DT(x)|$ 最大的位置插入 $\beta$ 材料。

---

## 第八部分：关键要点

1. **伴随方程的边界条件：**
   - **只**在 $\Gamma_L$ 固定 $p=0$
   - $\Gamma_R$ 上**不**固定（自由边界，通过弱形式右端项处理）

2. **伴随方程的右端符号：**
   - 对于**最大化**问题，右端第一项是**负号**
   - Neumann惩罚项的符号取决于具体实现

3. **拓扑导数的符号：**
   - 对于**最大化**问题，公式前面有**负号**
   - $DT < 0$ 表示插入材料有益

4. **物理直觉验证：**
   - 中心位置：$\nabla u$ 和 $\nabla p$ 都是水平向右
   - 内积 $\nabla u \cdot \nabla p > 0$
   - $DT = -2\pi R^2 \cdot A \cdot (\text{正数}) < 0$ ✓
   - 所以材料应该在中心 ✓

---

## 附录：常见错误

### 错误1：伴随方程右端符号错
```freefem
// 错误：
+ int1d(Th,lblRgt)(kcell*q)  // 应该是负号

// 正确：
- int1d(Th,lblRgt)(kcell*q)
```

### 错误2：伴随方程边界条件过度约束
```freefem
// 错误：
+ on(lblLft,p=0) + on(lblRgt,p=0)  // 导致p≡0

// 正确：
+ on(lblLft,p=0)  // 只固定左边界
```

### 错误3：拓扑导数符号错
```freefem
// 错误（用于最小化）：
DTcell = 2*pi*R2 * gradP;

// 正确（用于最大化）：
DTcell = -2*pi*R2 * gradP;  // 负号！
```

---

这就是完整的数学推导！希望这次清楚了！
