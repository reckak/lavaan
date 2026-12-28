# N44: a composite at level 2 of a two-level model: sem() stops with
# "subscript out of bounds".

model <- "
  level: 1
    fw =~ y1 + y2 + y3
  level: 2
    c1 <~ w1 + w2
    fb =~ y1 + y2 + y3
    fb ~ c1
"
fails(sem(model, Demo.twolevel, cluster = "cluster"), "subscript")
