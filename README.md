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

| 命令 | 预期行为 |
| --- | --- |
| `python3 -m cosineforge.demo bounded_fit` | 对二次曲线先重拟合再收紧证据，复核全区上界和预算耗尽结果 |
| `python3 -m cosineforge.demo regional_seams` | 分别读取断点两侧、验证初始化预算原子性和查询归右规则 |
