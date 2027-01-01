# The models of the test series: a model, a setting (estimator and options) and
# a data set are combined to a case. To add a combination, add a row to
# 'case_table'.

items <- function(x, v = "y") paste0(v, x, collapse = " + ")

one_level_models <- function(v = "y") {
  f <- c(paste("f1 =~", items(1:3, v)), paste("f2 =~", items(4:6, v)),
         paste("f3 =~", items(7:9, v)))
  all <- paste(f, collapse = "\n")
  two <- paste(f[1:2], collapse = "\n")
  y <- function(i) paste0(v, i)
  c(cfa1 = f[1],
    cfa1b = paste("f1 =~", items(1:5, v)),
    cfa3 = all,
    cross = paste0(all, "\nf1 =~ ", y(5), "\nf3 =~ ", y(2)),
    rescov = paste0(all, "\n", y(5), " ~~ ", y(8)),
    second = paste0(all, "\nh =~ f1 + f2 + f3"),
    bifactor = paste0("h =~ ", items(1:9, v), "\n", all,
                      "\nh ~~ 0*f1 + 0*f2 + 0*f3\nf1 ~~ 0*f2 + 0*f3\n",
                      "f2 ~~ 0*f3"),
    sem = paste0(all, "\nf2 ~ f1\nf3 ~ f1 + f2"),
    mimic = paste0(two, "\nf1 ~ x + z\nf2 ~ f1 + x"),
    direct = paste0(all, "\nf1 ~ x\nf2 ~ f1\nf3 ~ f1 + f2\n", y(9), " ~ x"),
    direct1 = paste0("f1 =~ ", items(1:3, v), "\nf1 ~ x\n", y(3), " ~ x + z"),
    outcome = paste0(two, "\nf2 ~ f1\no1 ~ f1 + x\no2 ~ o1"),
    predictor = paste0(two, "\no1 ~ x\nf1 ~ o1\nf2 ~ f1 + o1"),
    single = paste0("f1 =~ ", items(1:3, v), "\nf2 =~ ", y(4), "\nf2 ~ f1"),
    equal = paste0("f1 =~ ", y(1), " + a*", y(2), " + a*", y(3), "\nf2 =~ ",
                   y(4), " + b*", y(5), " + c*", y(6), "\nb == 2*c\nd := a*b"),
    path = paste0(y(1), " ~ x + z\n", y(2), " ~ ", y(1), " + x"),
    covariances = paste0(y(1), " ~~ ", y(2), "\n", y(4), " ~ x"),
    composite = paste0("c1 <~ ", items(1:3, v), "\nf2 =~ ", items(4:6, v),
                       "\nf2 ~ c1\no1 ~ c1"),
    composites = paste0("c1 <~ ", items(1:3, v), "\nc2 <~ ", items(4:6, v),
                        "\nc3 <~ ", items(7:9, v), "\nc2 ~ c1\nc3 ~ c2"),
    growth = paste0("i =~ 1*t1 + 1*t2 + 1*t3 + 1*t4\n",
                    "s =~ 0*t1 + 1*t2 + 2*t3 + 3*t4\ni ~ x\ns ~ x"),
    groups = paste0("group: b\n", all, "\ngroup: a\nf1 =~ ",
                    items(c(2, 1, 3), v), "\nf3 =~ ", items(8:9, v), " + ",
                    y(7)),
    groups_x = paste0("group: a\nf1 =~ ", items(1:3, v),
                      "\nf1 ~ x\ngroup: b\nf1 =~ ", items(1:3, v),
                      "\nf1 ~ z + x"),
    improper = paste0("f1 =~ ", items(1:3, v), "\nf2 =~ ", items(c(1, 2, 4), v))
  )
}

two_level_models <- function(v = "y") {
  within <- paste("fw =~", items(1:4, v))
  between <- paste("fb =~", items(1:4, v))
  model <- function(w = NULL, b = NULL) {
    paste(c("level: 1", within, w, "level: 2", between, b), collapse = "\n")
  }
  groups <- function(a, b) paste("group: b", a, "group: a", b, sep = "\n")
  c(two = model(),
    two_x = model("fw ~ z", "fb ~ w"),
    two_both = model("fw ~ x + z", "fb ~ w + x"),
    two_endo = model("fw ~ x\nx ~ z", "fb ~ w + x"),
    two_outcome = model("o ~ fw + z", "o ~ fb + w"),
    two_composite = model("fw ~ z", "cb <~ c1 + c2\nfb ~ cb"),
    two_saturated = paste0("level: 1\n", within, "\nlevel: 2\ny1 ~~ y1 + y2 + ",
                           "y3 + y4\ny2 ~~ y2 + y3 + y4\ny3 ~~ y3 + y4\n",
                           "y4 ~~ y4"),
    two_groups = groups(model(), model()),
    two_groups_x = groups(model("fw ~ z", "fb ~ w"),
                          model("fw ~ z + x", "fb ~ w + a")),
    two_no_factor = paste0("level: 1\n", within, "\nfw ~ z\nlevel: 2\n",
                           "y1 ~ w\ny2 ~ w\ny3 ~ w\ny4 ~ w")
  )
}

settings <- list(
  ML = list(),
  MLmeans = list(meanstructure = TRUE),
  std.lv = list(std.lv = TRUE),
  MLR = list(estimator = "MLR"),
  MLM = list(estimator = "MLM"),
  MLMV = list(estimator = "MLMV"),
  wishart = list(likelihood = "wishart"),
  expected = list(information = "expected", se = "robust.huber.white"),
  FIML = list(missing = "ml"),
  FIMLR = list(missing = "ml", estimator = "MLR"),
  FIMLx = list(missing = "ml.x"),
  twostage = list(missing = "robust.two.stage"),
  GLS = list(estimator = "GLS"),
  WLS = list(estimator = "WLS"),
  ULS = list(estimator = "ULS"),
  DWLS = list(estimator = "DWLS"),
  WLSMV = list(estimator = "WLSMV", ordered = TRUE),
  theta = list(estimator = "WLSMV", ordered = TRUE,
               parameterization = "theta"),
  ULSMV = list(estimator = "ULSMV", ordered = TRUE),
  WLSord = list(estimator = "WLS", ordered = TRUE),
  pairwise = list(estimator = "WLSMV", ordered = TRUE, missing = "pairwise"),
  PML = list(estimator = "PML", ordered = TRUE),
  MML = list(estimator = "MML", ordered = TRUE, integration.ngh = 9),
  MMLnum = list(estimator = "MML"),
  mixed = list(estimator = "WLSMV", mixed = TRUE),
  mixedPML = list(estimator = "PML", mixed = TRUE),
  correlation = list(correlation = TRUE),
  corGLS = list(correlation = TRUE, estimator = "GLS"),
  corWLS = list(correlation = TRUE, estimator = "WLS"),
  weightscor = list(sampling.weights = "w", correlation = TRUE,
                    estimator = "WLS"),
  condx = list(conditional.x = TRUE),
  condxR = list(conditional.x = TRUE, estimator = "MLR"),
  condxF = list(conditional.x = FALSE, estimator = "WLSMV", ordered = TRUE),
  condxfiml = list(conditional.x = TRUE, missing = "ml"),
  randomx = list(fixed.x = FALSE),
  randomxR = list(fixed.x = FALSE, estimator = "MLR"),
  weights = list(sampling.weights = "w"),
  weightsR = list(sampling.weights = "w", estimator = "MLR"),
  weightsFIML = list(sampling.weights = "w", missing = "ml"),
  weightscluster = list(sampling.weights = "w", cluster = "id"),
  weightsclusterFIML = list(sampling.weights = "w", cluster = "id",
                            missing = "ml"),
  weightsWLSMV = list(sampling.weights = "w", estimator = "WLSMV",
                      ordered = TRUE),
  weightsPML = list(sampling.weights = "w", estimator = "PML", ordered = TRUE),
  weightsmixedPML = list(sampling.weights = "w", estimator = "PML",
                         mixed = TRUE),
  weightsMLM = list(sampling.weights = "w", test = "satorra.bentler"),
  weightsWishart = list(sampling.weights = "w", estimator = "MLR",
                        likelihood = "wishart"),
  weightscondx = list(sampling.weights = "w", conditional.x = TRUE,
                      estimator = "MLR"),
  cluster = list(cluster = "id", estimator = "MLR"),
  clusterFIML = list(cluster = "id", estimator = "MLR", missing = "ml"),
  clustertwostage = list(cluster = "id", estimator = "GLS",
                         missing = "robust.two.stage"),
  clustercondx = list(cluster = "id", estimator = "MLR", conditional.x = TRUE),
  clusterWLSMV = list(cluster = "id", estimator = "WLSMV", ordered = TRUE),
  covariances = list(from = "moments"),
  bounds = list(bounds = "standard"),
  bootstrap = list(se = "bootstrap", bootstrap = 20, iseed = 1)
)

# model, settings, data; a star marks the cases of the quick set
case_table <- c(
  # one level, numeric
  "cfa1 | ML* MLR GLS ULS covariances | one",
  "cfa3 | ML* MLmeans std.lv MLR* MLM* MLMV wishart expected GLS* WLS* ULS* | one",
  "cfa3 | DWLS correlation* corGLS corWLS weights weightsR* cluster* | one",
  "cfa3 | covariances* bounds bootstrap weightsWishart weightscluster | one",
  "cfa3 | FIML* FIMLR twostage weightsFIML clusterFIML* | one_missing",
  "cfa3 | weightsclusterFIML clustertwostage | one_missing",
  "cfa3 | ML* FIML | one_units",
  "cfa3 | ML MLR | small",
  "cfa1b | ML* | singular",
  "cross | ML* MLR GLS | one",
  "cross | FIML | one_missing",
  "rescov | ML* MLR | one",
  "second | ML* MLR WLS | one",
  "second | FIML* | one_missing",
  "bifactor | ML* MLR | one",
  "bifactor | FIML* | one_missing",
  "sem | ML* MLR MLM GLS | one",
  "mimic | ML* MLR* MLmeans condx* condxR randomx GLS WLS correlation | one",
  "mimic | weightsR weightscondx* cluster clustercondx* corWLS | one",
  "mimic | weightscor weightsMLM | one",
  "mimic | FIML* condxfiml FIMLR clusterFIML | one_missing",
  "mimic | FIMLx* | one_missing_x",
  "mimic | ML condx | one_units",
  "direct | ML* condx* MLR randomx | one",
  "direct | FIML condxfiml* | one_missing",
  "outcome | ML* MLmeans* condx MLR | one",
  "outcome | FIML* | one_missing",
  "predictor | ML* MLmeans condx | one",
  "predictor | FIML | one_missing",
  "single | ML* MLR | one",
  "equal | ML* MLR GLS | one",
  "path | ML* MLmeans condx* MLR | one",
  "covariances | MLmeans* | one",
  "composite | ML* MLmeans MLR | one",
  "composite | FIML | one_missing",
  "composite | ML* | one_units",
  "composites | MLmeans* | one",
  "improper | ML* MLR | one",
  # growth
  "growth | ML* MLR condx | one",
  "growth | FIML* | one_missing",
  # groups
  "cfa3 | groups:ML* groups:MLR groups:GLS groups:WLS groups:covariances | one",
  "cfa3 | metric:ML* scalar:ML* scalar:MLR scalar:MLM strict:ML | one",
  "cfa3 | scalar:FIML* groups:weightsR* groups:cluster | one_missing",
  "mimic | groups:ML* scalar:condx* scalar:MLR groups:weightscondx | one",
  "groups | groups:ML* groups:MLR groups:WLSMV* groups:mixed* | one",
  "groups | groups:FIML | one_missing",
  "groups_x | groups:ML* groups:condx groups:condxF groups:WLSMV | one",
  # ordered and mixed data
  "cfa1 | WLSMV* PML MML* WLSord | one",
  "cfa3 | WLSMV* theta* ULSMV WLSord weightsWLSMV* clusterWLSMV | one",
  "cfa3 | mixed* | one",
  "cfa3 | pairwise* | one_missing",
  "cfa1b | WLSMV* | ordered_edge",
  "cfa1b | PML* weightsPML | one",
  "cfa1 | mixedPML* weightsmixedPML | one",
  "cross | WLSMV theta | one",
  "rescov | WLSMV* | one",
  "second | WLSMV* theta | one",
  "bifactor | WLSMV | one",
  "sem | WLSMV* | one",
  "mimic | WLSMV* theta condxF* mixed weightsWLSMV | one",
  "mimic | pairwise | one_missing",
  "direct | WLSMV* mixed condxF | one",
  "direct1 | MML* PML | one",
  "outcome | WLSMV* mixed | one",
  "predictor | WLSMV | one",
  "single | WLSMV | one",
  "equal | WLSMV | one",
  "path | WLSMV* | one",
  "composite | WLSMV* | one",
  "cfa1 | MMLnum* | one",
  "direct1 | MMLnum | one",
  "cfa3 | groups:WLSMV* scalar:WLSMV* scalar:theta strict:theta | one",
  "mimic | scalar:WLSMV* | one",
  # two levels
  "two | ML* MLR* WLS | two",
  "two | FIML* | two_missing",
  "two | WLSMV* | two",
  "two_x | ML* MLR* condx* condxR randomx | two",
  "two_x | FIML | two_missing",
  "two_x | WLSMV | two",
  "two_both | ML* condx* condxR randomx MLR | two",
  "two_both | FIML | two_missing",
  "two_endo | ML* randomx | two",
  "two_outcome | ML* condx | two",
  "two_composite | ML* | two",
  "two_saturated | ML* | two",
  "two_no_factor | ML* | two",
  "two two_saturated | ML | two_singular",
  "two_groups | groups:ML* groups:MLR | two",
  "two_groups_x | groups:ML* groups:randomx* groups:condx | two",
  "two_groups_x | groups:FIML | two_missing"
)

group_options <- list(
  groups = list(),
  metric = list(group.equal = "loadings"),
  scalar = list(group.equal = c("loadings", "intercepts", "thresholds")),
  strict = list(group.equal = c("loadings", "intercepts", "thresholds",
                                "residuals"))
)

make_case <- function(model, setting, data) {
  grouping <- if (grepl(":", setting)) sub(":.*", "", setting)
  opt <- settings[[sub(".*:", "", setting)]]
  if (is.null(opt)) stop("unknown setting: ", setting)
  two <- startsWith(data, "two")
  v <- if (isTRUE(opt$ordered)) if (two) "v" else "u" else "y"
  syntax <- if (two) two_level_models(v)[[model]] else
    one_level_models(v)[[model]]
  if (isTRUE(opt$mixed)) { # one item of every factor is numeric
    syntax <- gsub("\\by([1245689])\\b", "u\\1", syntax)
    opt$ordered <- paste0("u", c(1, 2, 4, 5, 6, 8, 9))
    opt$mixed <- NULL
  } else if (isTRUE(opt$ordered)) {
    opt$ordered <- paste0(v, seq_len(if (two) 4 else 9))
  }
  if (!is.null(opt$ordered)) {
    opt$ordered <- Filter(function(i) grepl(paste0("\\b", i, "\\b"), syntax),
                          opt$ordered)
  }
  if (!is.null(grouping)) {
    opt <- c(opt, list(group = "g"), group_options[[grouping]])
    if (!any(grepl("|", unlist(opt$ordered), fixed = TRUE)) &&
          is.null(opt$ordered)) {
      opt$group.equal <- setdiff(opt$group.equal, "thresholds")
    }
    if (!length(opt$group.equal)) opt$group.equal <- NULL
    if (two || startsWith(syntax, "group:")) {
      # the order in the syntax (see N61)
      opt$group.label <- sub("group: ", "", regmatches(
        syntax, gregexpr("group: [a-z]", syntax))[[1]])
    }
  }
  if (two) opt$cluster <- "id"
  list(id = paste(model, sub(":", "_", setting), data, sep = "."),
       type = "fit", fun = if (model == "growth") "growth" else "sem",
       model = syntax, data = data, options = opt)
}

fit_cases <- function() {
  out <- list()
  for (row in case_table) {
    part <- trimws(strsplit(row, "|", fixed = TRUE)[[1]])
    for (model in strsplit(part[1], " +")[[1]]) {
      for (setting in strsplit(part[2], " +")[[1]]) {
        case <- make_case(model, sub("\\*$", "", setting), part[3])
        case$quick <- grepl("\\*$", setting)
        out[[case$id]] <- case
      }
    }
  }
  out
}
