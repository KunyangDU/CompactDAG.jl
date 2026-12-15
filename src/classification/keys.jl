"""
    lclasskey(t, b)

返回切口 `b ∈ 0:length(t)` 左侧的键，默认取 `t[1:b]`。仅在
`recurrence=false` 时调用。所有 term 在 `b=0` 的空前缀键必须同类。
"""
lclasskey(t, b) = t[1:b]

"""
    rclasskey(t, b)

返回切口 `b ∈ 0:length(t)` 右侧的键，默认取 `t[(b+1):length(t)]`。
仅在 `recurrence=false` 时调用。所有 term 在末端的空后缀键必须同类。
"""
rclasskey(t, b) = t[(b + 1):length(t)]

"""
    sclasskey(t, l)

返回物理格点 `l ∈ 1:length(t)` 的等价键，默认取 `t[l]`。所有键按
`isequal` 和 `hash` 分组。可为自己的 term 类型特化此方法。
默认建图仅调用此钩子并按单点序列推导前后缀。多线程时不同格点可并发调用。
"""
sclasskey(t, l) = t[l]
