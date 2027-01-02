# 两个邻居的响应复算

[推导、范围与判据](../../../../manuscript/theory/finite-t-review-cold.md) · [闭区间证据](cover.json)

从仓库根目录执行。`cover.json` 保存运行前的版本、脚本及对照输入的 SHA-256、十进制精度、参数与递归摘要。本计算单核运行，无随机抽样。选择不存在的路径以避免覆盖。与归档逐字段比较时允许基础提交号和解释器版本不同。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
& $py code/src/ft_tc_review_cold.py --output tmp/review-neighbours.json
& $py -m unittest discover -s code/tests -p test_ft_tc_review_cold.py
~~~
