# Which function calls which function?
#
#   Rscript dev/scripts/callgraph.R                  # writes dev/callgraph.csv
#   Rscript dev/scripts/callgraph.R impact <name>    # who depends on it
#   Rscript dev/scripts/callgraph.R slot YLp         # who reads and writes @YLp
#
# In R: source this file, and use impact("lav_model_sigma").
#
# Limits (see dev/architecture.md):
# - calls by a computed name (get(), do.call()) are not visible. The known ones
#   are in by_name() below: add new ones there
# - dependencies through the slots of an object are not visible
# - many functions call each other in a cycle (lavaan() is called by functions
#   that it calls). Almost everything can reach them, so impact() sorts the
#   exported functions by the number of calls in between
if (!exists("dev_root")) {
  file <- grep("^--file=", commandArgs(), value = TRUE)
  source(if (length(file)) {
    file.path(dirname(sub("^--file=", "", file[1])), "common.R")
  } else {
    "dev/scripts/common.R"
  })
}
# calls that codetools can not see: the rotation criteria are called by a name
# that is computed (lav_mat_rotate_<method>), in every function that uses the
# variable method_fname as a function
rotation_criteria <- paste0("lav_mat_rotate_", c(
  "bentler", "bigeomin", "biquartimin", "cf", "entropy", "geomin", "infomax",
  "mccammon", "oblimax", "oblimin", "orthomax", "pst", "quartimax",
  "quartimin", "simplimax", "tandem1", "tandem2", "target", "varimax"))
by_name <- function(defs) {
  stopifnot(rotation_criteria %in% names(defs))
  caller <- names(defs)[vapply(defs, function(d) {
    any(grepl("(do\\.call|get)\\(method_fname", deparse(d$value)))
  }, NA)]
  expand.grid(caller = caller, callee = rotation_criteria,
              kind = "computed name", stringsAsFactors = FALSE)
}
# S3 methods are only connected in NAMESPACE: S3method(generic, class, function)
s3_methods <- function(defs) {
  ns <- parse(file.path(dev_root(), "NAMESPACE"), keep.source = FALSE)
  do.call(rbind, lapply(as.list(ns), function(e) {
    if (identical(e[[1]], as.name("S3method")) && length(e) == 4) {
      generic <- as.character(e[[2]])
      caller <- if (generic %in% names(defs)) generic else
        paste0(generic, "(", as.character(e[[3]]), ")")
      data.frame(caller = caller, callee = as.character(e[[4]]),
                 kind = "S3 method")
    }
  }))
}
# S4 methods, with names such as "summary(lavaan)"
s4_methods <- function(files) {
  rows <- list()
  for (file in files) {
    for (e in as.list(parse(file, keep.source = FALSE, encoding = "UTF-8"))) {
      if (is.call(e) && identical(e[[1]], as.name("setMethod"))) {
        fun <- Filter(function(z) is.call(z) &&
                        identical(z[[1]], as.name("function")), as.list(e))
        # the class: "lavaan", or signature(object = "lavaan")
        class <- if (is.call(e[[3]])) e[[3]][[2]] else e[[3]]
        if (length(fun)) {
          rows[[paste0(e[[2]], "(", class, ")")]] <-
            list(file = basename(file), value = fun[[1]])
        }
      }
    }
  }
  rows
}
call_edges <- function() {
  defs <- package_functions()
  files <- list.files(file.path(dev_root(), "R"), "\\.[Rr]$",
                      full.names = TRUE)
  methods <- s4_methods(files)
  is_function <- vapply(defs, function(d) {
    is.call(d$value) && identical(d$value[[1]], as.name("function"))
  }, NA)
  names_all <- names(defs)
  one <- function(name, def) {
    value <- def$value
    if (is.name(value)) { # an alias: old_name <- new_name
      callee <- intersect(as.character(value), names_all)
      return(if (length(callee)) {
        data.frame(caller = name, callee = callee, kind = "alias")
      })
    }
    if (is.call(value) && identical(value[[1]], as.name("lav_alias"))) {
      return(data.frame(caller = name, callee = as.character(value[[2]]),
                        kind = "alias"))
    }
    fun <- tryCatch(eval(value, new.env(parent = baseenv())),
                    error = function(e) NULL)
    if (!is.function(fun)) return(NULL)
    globals <- codetools::findGlobals(fun, merge = FALSE)
    called <- intersect(globals$functions, names_all)
    # functions that are passed as an argument, or in do.call("name")
    strings <- unique(unlist(rapply(list(body(fun)), character_leaves,
                                    how = "unlist")))
    passed <- setdiff(intersect(c(globals$variables, strings),
                                names_all[is_function]), called)
    rbind(if (length(called)) {
      data.frame(caller = name, callee = called, kind = "call")
    }, if (length(passed)) {
      data.frame(caller = name, callee = passed, kind = "name")
    })
  }
  edges <- do.call(rbind, c(Map(one, names(defs), defs),
                            Map(one, names(methods), methods),
                            list(by_name(defs), s3_methods(defs))))
  edges <- unique(edges[edges$caller != edges$callee, ])
  file_of <- vapply(c(defs, methods), `[[`, "", "file")
  edges$caller_file <- unname(file_of[edges$caller])
  edges$callee_file <- unname(file_of[edges$callee])
  edges <- edges[!duplicated(edges[c("caller", "callee")]), ]
  edges <- edges[order(edges$caller, edges$callee, method = "radix"), ]
  rownames(edges) <- NULL
  edges
}
# the strings in do.call("f", ...), match.fun("f") and get("f")
character_leaves <- function(e) {
  out <- character(0)
  walk <- function(e) {
    if (is.call(e)) {
      if (is.name(e[[1]]) && as.character(e[[1]]) %in%
            c("do.call", "match.fun", "get", "lapply", "sapply", "Map") &&
            length(e) > 1) {
        for (k in as.list(e)[-1]) if (is.character(k)) out <<- c(out, k)
      }
      for (k in as.list(e)) if (!missing(k)) walk(k)
    } else if (is.pairlist(e)) {
      for (k in as.list(e)) if (!missing(k)) walk(k)
    }
  }
  walk(e)
  out
}
read_edges <- function() {
  utils::read.csv(file.path(dev_root(), "dev/callgraph.csv"))
}
exported_functions <- function() {
  ns <- parse(file.path(dev_root(), "NAMESPACE"), keep.source = FALSE)
  out <- unlist(lapply(as.list(ns), function(e) {
    if (identical(e[[1]], as.name("S3method"))) {
      as.character(e[[2]])[1]
    } else if (as.character(e[[1]])[1] %in% c("export", "exportMethods")) {
      vapply(as.list(e)[-1], as.character, "")
    }
  }))
  unique(out)
}
# the number of calls between 'name' and everything that reaches it
distance_to <- function(edges, name) {
  distance <- stats::setNames(0L, name)
  new <- name
  while (length(new)) {
    new <- setdiff(edges$caller[edges$callee %in% new], names(distance))
    distance[new] <- max(distance) + 1L
  }
  distance[-1]
}
# the functions that call each other in the largest cycle
call_cycle <- function(edges) {
  g <- igraph::graph_from_data_frame(edges[c("caller", "callee")])
  parts <- igraph::components(g, mode = "strong")
  names(which(parts$membership == which.max(parts$csize)))
}
impact <- function(name, edges = read_edges(), print = TRUE) {
  if (!name %in% c(edges$caller, edges$callee)) {
    stop("no calls to or from ", name, "()")
  }
  # an alias is listed only if the function itself is not exported
  is_alias <- edges$kind == "alias"
  aliases <- edges$caller[is_alias & edges$callee %in% exported_functions()]
  distance <- distance_to(edges[!edges$caller %in% aliases, ], name)
  # methods are named "summary(lavaan)"
  exported <- sub("\\(.*", "", names(distance)) %in% exported_functions()
  cycle <- call_cycle(edges)
  out <- list(
    name = name,
    direct = sort(unique(edges$caller[edges$callee == name])),
    exported = distance[exported & !names(distance) %in% aliases],
    in_estimation = "lavaan" %in% c(name, names(distance)),
    in_cycle = name %in% cycle)
  if (print) {
    show <- function(title, x) {
      cat("\n", title, " (", length(x), ")\n", sep = "")
      if (length(x)) {
        cat(strwrap(paste(sort(x), collapse = ", "), indent = 2,
                    exdent = 2),
            sep = "\n")
      }
    }
    cat(name, "()\n", sep = "")
    show("direct callers", out$direct)
    cat("\nexported functions, by the length of the shortest chain of calls\n")
    for (k in sort(unique(out$exported))) {
      show(paste(k, if (k == 1) "call" else "calls"),
           names(out$exported)[out$exported == k])
    }
    if (out$in_estimation) {
      cat("\nIt can be used by lavaan(): then estimates, standard errors, tests",
          " and\neverything that is computed from a fitted object can change.\n",
          sep = "")
    }
    if (out$in_cycle) {
      cat("\nIt is one of the ", length(cycle), " functions that call each other ",
          "in a cycle: long chains\nof calls say little.\n", sep = "")
    }
  }
  invisible(out)
}
# which functions read and write a slot: slot_use("SampleStats"), or an element
# of a slot: slot_use("YLp")
slot_use <- function(name, print = TRUE) {
  defs <- package_functions()
  read <- write <- character(0)
  for (f in names(defs)) {
    found <- c(read = FALSE, write = FALSE)
    walk <- function(e, target = FALSE) {
      if (is.call(e)) {
        head <- if (is.name(e[[1]])) as.character(e[[1]]) else ""
        if (head %in% c("<-", "=", "<<-") && length(e) == 3) {
          walk(e[[2]], is.call(e[[2]]))
          walk(e[[3]])
          return(invisible())
        }
        if (head == "@" && identical(as.character(e[[3]]), name)) {
          found[if (target) "write" else "read"] <<- TRUE
        }
        # new("lavData", X = ...) and slot names as arguments
        if (head == "new" && name %in% names(e)) found["write"] <<- TRUE
        # x@a$b[i] <- value: only the first argument is a target
        for (k in seq_along(e)[-1]) {
          if (!identical(e[[k]], quote(expr = ))) {
            walk(e[[k]], target && k == 2L)
          }
        }
        if (is.call(e[[1]])) walk(e[[1]])
      } else if (is.pairlist(e)) {
        for (k in seq_along(e)) {
          if (!identical(e[[k]], quote(expr = ))) walk(e[[k]])
        }
      }
    }
    walk(defs[[f]]$value)
    if (found["read"]) read <- c(read, f)
    if (found["write"]) write <- c(write, f)
  }
  if (print) {
    for (what in c("write", "read")) {
      x <- sort(get(what))
      cat("\n@", name, ": ", length(x), " functions ", what, " it\n", sep = "")
      if (length(x)) cat(strwrap(paste(x, collapse = ", "), indent = 2,
                                 exdent = 2), sep = "\n")
    }
  }
  invisible(list(write = write, read = read))
}
if (!interactive() && any(grepl("callgraph\\.R$", commandArgs()))) {
  args <- commandArgs(trailingOnly = TRUE)
  if (length(args) > 1 && args[1] == "impact") {
    for (name in args[-1]) impact(name)
  } else if (length(args) > 1 && args[1] == "slot") {
    for (name in args[-1]) slot_use(name)
  } else {
    edges <- call_edges()
    con <- file(file.path(dev_root(), "dev/callgraph.csv"), "wb")
    utils::write.csv(edges, con, row.names = FALSE, quote = FALSE)
    close(con)
    cat(length(unique(c(edges$caller, edges$callee))), "functions,",
        nrow(edges), "calls, the largest cycle has",
        length(call_cycle(edges)), "functions\n")
  }
}
