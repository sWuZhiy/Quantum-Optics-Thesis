# 复核三临界交点所在转向曲线的行列式余项

[推导与范围](../../../../manuscript/theory/finite-t-review-tail.md) · [结果](summary.json) · [复核脚本](../../../../code/src/ft_tc_review_tail.py)

从项目根目录执行，输出须选新文件。程序只读原始判号表、全场表与交点定位记录，核对它们的直接依赖哈希。方法使用标准库有理数，无随机输入。记录中的 base 是本轮开始时的 Git 提交，hashes 另列新脚本及实际输入版本。每行的 z 对应旧表同一纵场段，X_max 是场轴检查终点，tail_upper 是本段扣减上界，cubic_lower 是扣减后的三次系数下界。中间段只取四次项非负部分。

~~~powershell
$py = 'D:\codex\quantum-optics-env\python.exe'
& $py -B code/src/ft_tc_review_tail.py --output tmp/recheck-tail.json
& $py -B -m unittest discover -s code/tests -p test_ft_tc_review_tail.py
~~~
