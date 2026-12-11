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
