# 面向可调用函数的分段 Chebyshev 代理

使用者是需要对昂贵且确定性的标量响应函数建立本地代理的数值算法开发者。

输入为有限浮点闭区间及确定性可调用函数。在初始网格都无法购买或分辨时抛出输入边界异常；细分阶段因样本、分段数或精度受限时返回既有完整覆盖及状态。返回的误差来自独立于插值节点的探测样点。跨段积分使用原始物理坐标，默认在内部断点归右段。

## 核心实体

标量响应源、物理区间、Lobatto 节点、探测节点、采样账本、代理系数、经验残差、覆盖段、接缝。

## 工作流合同

| 入口 | 正常行为 | 边界或失败 |
| --- | --- | --- |
| `cosineforge.adaptive:fit` | 实参被映射到节点并拟合到给定探测误差 | 模型可用状态由独立探测残差决定 |
| `cosineforge.adaptive:fit` | 先处理误差较大的区段并保持完整覆盖 | 预算不足返回原分段及样本限额状态 |
| `cosineforge.batch:query` | 边界及重复查询保持确定归属和输入次序 | 区间外不做外推 |
| `cosineforge.integrate:area` | 积分与解析样例核对并计算物理坐标导数 | 区段归属遗漏会使跨段结果偏差 |
| `cosineforge.combine:multiply_curves` | 用共同覆盖和切点对齐后计算乘积与裁剪误差界 | 无共同覆盖不能构造乘积 |
| `cosineforge.delivery:deliver` | 经原乘积入口交付自包含分段，接收方独立查询读数与物理变化率 | 窄交叠不拒绝；溢出通道单独报告且另一通道可取 |
| `cosineforge.audit:report` | 用独立坐标检查最大绝对误差并检查接缝跳跃 | 稀疏探测可能漏检尖峰 |
| `cosineforge.observe:collect` | 重读同一物理样点不再次调用源函数 | 整组样点无法承受时不开始新采样 |
| `cosineforge.adaptive:fit` | 保持双子分段的预算原子性 | 首次网格坍缩时报告精度边界 |
| `cosineforge.remesh:rebase` | 重映射后在重叠的物理点保留数值 | 拒绝越界子域 |
| `cosineforge.integrate:area` | 翻转积分方向只改变符号且零宽区间为零 | 范围越界被拒绝 |

## 模块职责

| 源文件 | 职责 | 入口或实体 |
| --- | --- | --- |
| `cosineforge/__init__.py` | Budgeted Chebyshev approximation and piecewise calculus. | `Domain`, `Series`, `Piecewise`, `Fit`, `fit`, `derivative`, `area`, `multiply_curves` |
| `cosineforge/adaptive.py` | Allocate whole grids to worst-error segments while preserving coverage on exhaustion. | `Fit`, `fit` |
| `cosineforge/audit.py` | Compare recurrence results and independent source samples over each segment. | `report` |
| `cosineforge/batch.py` | Evaluate ordered external queries without changing result order. | `query` |
| `cosineforge/boundaries.py` | Build the common subdivision over the overlap of two curves. | `common` |
| `cosineforge/clenshaw.py` | Evaluate a Chebyshev series via the backward recurrence. | `evaluate` |
| `cosineforge/clip.py` | Enumerate the covered intersection of an integration window and each segment. | `pieces` |
| `cosineforge/combine.py` | Multiply piecewise polynomials while honoring each operand's subdivision. | `multiply_curves`, `deliver` |
| `cosineforge/delivery.py` | Wrap the original product entry in a self-contained, independently queryable and differentiable delivery with per-channel range reports and JSON handover. | `Delivery`, `PointAcceptance`, `DeliveryReport`, `Channel`, `deliver`, `acceptance_report` |
| `cosineforge/acceptance.py` | Accept two published proxies at recorded points through the delivery contract. | `accept`, `deliver` |
| `cosineforge/continuity.py` | Read both values at every interior junction. | `jumps` |
| `cosineforge/cover.py` | Enforce an ordered, gap-free partition. | `validate` |
| `cosineforge/demo.py` | Exercise smooth fitting, coverage and composite calculus through public results. | `run` |
| `cosineforge/differentiate.py` | Differentiate in normalized coordinates and apply the physical scale. | `derivative` |
| `cosineforge/domain.py` | Represent a finite interval with a representable affine scale. | `Domain` |
| `cosineforge/fit.py` | Fit and independently probe one segment using the caller's sample ledger. | `segment` |
| `cosineforge/integrate.py` | Integrate over a composite window with compensated term summation. | `area` |
| `cosineforge/lobatto.py` | Construct the endpoint-including interpolation grid. | `grid` |
| `cosineforge/locate.py` | Locate a segment with a right-side rule at interior junctions. | `index` |
| `cosineforge/nodes.py` | Map a grid to physical coordinates and detect collapsed samples. | `PrecisionLimit`, `position` |
| `cosineforge/observe.py` | Collect separate interpolation and validation observations in one budget transaction. | `sample_points`, `collect` |
| `cosineforge/piecewise.py` | Bind segment data and the immutable lookup index. | `Piecewise` |
| `cosineforge/primitive.py` | Integrate each Chebyshev basis term in coefficient space. | `primitive` |
| `cosineforge/probes.py` | Construct a separate half-offset validation grid. | `grid` |
| `cosineforge/product.py` | Multiply two local series via Chebyshev product identities. | `multiply` |
| `cosineforge/quality.py` | Publish empirical maximum error and its physical coordinate. | `Quality`, `assess` |
| `cosineforge/reference.py` | Evaluate directly using trigonometric basis identities as an independent path. | `value` |
| `cosineforge/remesh.py` | Express one polynomial on a subinterval in its local coordinate basis. | `rebase` |
| `cosineforge/reuse.py` | Account for calls to a deterministic source and reuse coincident nodes. | `BudgetExhausted`, `Observations` |
| `cosineforge/segment_integral.py` | Apply a local antiderivative to a pair of physical coordinates. | `between` |
| `cosineforge/series.py` | Validate finite coefficients and expose physical-coordinate evaluation. | `Series` |
| `cosineforge/split.py` | Bisect a domain only if the midpoint remains strictly internal. | `halves` |
| `cosineforge/tails.py` | Compute coefficient-tail magnitude for numerical inspection. | `l1` |
| `cosineforge/transform.py` | Convert Lobatto values into standard (unprimed) Chebyshev coefficients. | `coefficients` |
| `cosineforge/truncate.py` | Clip polynomial degree and attach a uniform discarded-term bound. | `drop` |

## 验证边界

本项目按 README 的本地命令验证输入、核心计算以及有限参考样例。完整测试套件延后建设。

## 新增工作流

- `bounded_fit` 验证有界全区拟合。有证据超差时重拟合，区间证据不足时加测。保留未达标上界和失败原因。
- `regional_seams` 验证断点双侧独立采样。按区域区分断点左右值且右侧归属一致。初始预算不够时无来源调用。
- `product_delivery` 经 `combine:multiply_curves` 交付接收方可独立查询和求导的乘积分段。精确系数走有理数累加与系数空间仿射重表达，窄到只含两个端点的交叠不拒绝；换序与等价分段在原物理坐标同标准。正常非零相对误差 ≤1e-9，次正规允许一个最小浮点间距且符号正确，真零可识别；读数或变化率超出有限表示范围时分通道报告，另一可表示通道仍可从交付（含 JSON 负载）取得。
