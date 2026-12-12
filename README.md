# solo-0201-cosine-forge

面向可调用函数的分段 Chebyshev 代理。用带预算的 Lobatto 取样拟合分段代理，交付可查询多项式、经验误差、导数与积分。

## 运行

在项目根目录使用 Python 3.11.2。只依赖标准库，无需安装步骤。

```sh
python3 -m compileall -q cosineforge
python3 -m cosineforge.demo fit
```

## 调用示例

```python
from math import isclose
from cosineforge import Domain, area, fit

result = fit(lambda x: 1 + x*x, Domain(-1, 1), tolerance=1e-10)
assert result.status == 'probed'
assert isclose(result.curve(0.5), 1.25)
assert isclose(area(result.curve, -1, 1), 8/3)
```

## 输入和运行边界

输入为有限浮点闭区间及确定性可调用函数。在初始网格都无法购买或分辨时抛出输入边界异常；细分阶段因样本、分段数或精度受限时返回既有完整覆盖及状态。返回的误差来自独立于插值节点的探测样点。跨段积分使用原始物理坐标，默认在内部断点归右段。

## 工作流验证

| 命令 | 预期行为 |
| --- | --- |
| `python3 -m cosineforge.demo fit` | 实参被映射到节点并拟合到给定探测误差 |
| `python3 -m cosineforge.demo adaptive` | 先处理误差较大的区段并保持完整覆盖 |
| `python3 -m cosineforge.demo evaluate` | 边界及重复查询保持确定归属和输入次序 |
| `python3 -m cosineforge.demo calculus` | 积分与解析样例核对并计算物理坐标导数 |
| `python3 -m cosineforge.demo algebra` | 用共同覆盖和切点对齐后计算乘积与裁剪误差界 |
| `python3 -m cosineforge.demo audit` | 用独立坐标检查最大绝对误差并检查接缝跳跃 |
| `python3 -m cosineforge.demo sample_grid` | 重读同一物理样点不再次调用源函数 |
| `python3 -m cosineforge.demo precision` | 保持双子分段的预算原子性 |
| `python3 -m cosineforge.demo restrict` | 重映射后在重叠的物理点保留数值 |
| `python3 -m cosineforge.demo oriented_area` | 翻转积分方向只改变符号且零宽区间为零 |

每个命令以固定输入执行实际入口并检查结果，成功打印 `PASS`。目前以运行样例和算法参考器验证，完整测试套件延后建设。

## 带全区误差界的拟合

已有 `fit` 提供经验探测。`fit_bounded` 接收覆盖连续区间的 `Region`，在一个总预算下交付分段代理和各段的误差上下界。每个区域单独定义来源，因此共享坐标可分别取左右极限，查询在接口处仍归右段。初始网格整体核查预算，再开始调用来源。后续对证据不足的段加测，对已有超差证据的段尝试重拟合。预算不足时保持完整覆盖，并逐段说明限制原因。

```python
from fractions import Fraction
from cosineforge import Domain, Region, fit_bounded

regions = (
    Region(Domain(-1, 0), lambda x: 1, lipschitz=0),
    Region(Domain(0, 1), lambda x: 3, lipschitz=0),
)
report = fit_bounded(regions, degree=1, tolerance=0, budget=10)
assert report.status == 'bounded'
assert report.exact_value(Fraction(-1, 8)) == 1
assert report.exact_value(0) == 3
assert all(item.upper == 0 for item in report.certificates)
```

误差界的前提是调用方提供有效的源 Lipschitz 常数，以及转换成浮点后的样本绝对误差上限 `sample_error`。默认零误差适用于返回精确值的来源。误差区间与 `exact_value` 使用有理数计算，针对存储系数和实际区间端点所定义的多项式。原有 `curve(x)` 仍用浮点计算。`bounded` 表示所有段的上界达到容差，`limited` 保留未达标的上界和限制原因。

## 乘积交付与验收

两份已发布的分段代理通过原乘积入口 `cosineforge.combine:multiply_curves` 合成共同覆盖上的乘积分段；`cosineforge.delivery:deliver(left, right)` 只在其结果外绑定接收方所需的查询与求导层，返回 `Delivery`。交叠细分仍取两侧全部原断点，内部断点处查询归右段；重表达改用系数空间的精确仿射变换（有理数展开 Chebyshev/单项式基后正确舍入），因此宽度只容得下两个相邻浮点端点的交叠也不会触发采样网格坍缩。乘积系数在有理数累加后一次舍入，交换两件顺序或改用等价分段重交，物理坐标读数与变化率一致。

```python
from cosineforge import Domain, Piecewise, Series, deliver

left = Piecewise((Series(Domain(-1, 0), (0.5, 0.5)),
                  Series(Domain(0, 1), (2.5, -0.5))))
right = Piecewise((Series(Domain(-0.5, 1.5), (1.75, 1.0, 0.5)),))
delivery = deliver(left, right)          # 内部仍调用 multiply_curves
record = delivery.at(0.0)                # PointAcceptance
record.value                             # 乘积读数（float，溢出为 ±inf）
record.derivative                        # 原物理坐标下的逐段变化率
record.reading.status                    # zero | subnormal | finite | overflow
record.rate.status                      # 每个通道独立判定
report = delivery.check([-0.25, 0.0, 0.4, 1.0])
report.overflow_reports                  # 超出有限表示范围的通道单独列出
```

查询与求导走存储系数的精确有理数车道（端点也按记录的精确二进制值处理），再正确舍入到 float64：正常非零结果相对误差远小于 `1e-9`；次正规结果按一个最小浮点间距（`2**-1074`）核对且非零符号正确；精确零报告为 `zero` 与 `0.0`。乘积或变化率超出有限表示范围时，对应通道报告 `overflow`（带符号），另一可表示通道仍可正常取得；极端尺度的系数以 `Series.scale_exp` 的二的幂车道保存，不要求系数本身全部落在普通浮点量级。

接收方只有交件时，可用 `delivery.to_json()` / `Delivery.from_json(text)` 或 `write_json` / `read_json` 传递自包含负载（各段端点、Chebyshev 系数与车道指数），重载后的 `Delivery` 提供相同的 `query`/`derivative`/`at`/`check`，不引用原代理或仪器。`cosineforge.acceptance.accept(left, right, points)` 是同一流程的验收别名。

| 命令 | 预期行为 |
| --- | --- |
| `python3 -m cosineforge.demo bounded_fit` | 对二次曲线先重拟合再收紧证据，复核全区上界和预算耗尽结果 |
| `python3 -m cosineforge.demo regional_seams` | 分别读取断点两侧、验证初始化预算原子性和查询归右规则 |
| `python3 -m cosineforge.demo product_delivery` | 经原乘积入口交付可独立查询/求导的分段结果，覆盖一端点宽交叠、次正规、真零与溢出分项报告 |
| `python3 -m unittest discover -s tests` | 运行交付合同的 unittest 套件（9 项） |
