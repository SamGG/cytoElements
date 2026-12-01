# Minimal test of the transformation table functions on a real flowBunch:
# read the transformation of each channel, suggest cofactors from the cells,
# change one channel, check the result on a plot. Nothing is written to disk
# (the flowBunch stays as it is, the change is in memory only).
#
# Run it section by section. Edit the CONFIGURATION block only.

library(cytoElements)

# ---- CONFIGURATION ---------------------------------------------------------
fb_dir   <- "path/to/flowbunch/folder"   # folder holding <name>-flowBunch.rds
fb_dir   <- "C:/demo/ws291_eswar26/AADNTPD_flowbunch_create/data"
n_cells  <- 5000                         # cells per file for the preview
seed     <- 1
channel  <- NULL                         # channel to look at; NULL = the first marker

# ---- 1. The transformation of each channel -----------------------------------
fb <- fb_open(project_dir = fb_dir, from = "rdata", check_fcs = FALSE)
tab <- fb_tr_get_table(fb)
print(tab)                               # channel, antigen, method, params
if (is.null(channel)) channel <- tab$channel[1]
stopifnot(channel %in% tab$channel)

# ---- 2. Load a sample of cells (compensated, not transformed) ----------------
# do_transform is off: the values are the ones the editor would show
fb@options$do_transform <- FALSE
fb <- fb_load_cells(fb, sampling = "ceil", n_cells = n_cells, seed = seed,
                    verbose = 0)
cat("Cells loaded:", nrow(fb@exprs), "in", length(unique(fb@exprs$file_no)),
    "file(s)\n")

# ---- 3. A cofactor suggested from the negative values -------------------------
suggested <- fb_tr_suggest_cofactors(fb)
print(round(suggested, 1))               # NA: not enough negative values
cat("Current cofactor of", channel, ":", tab$params[tab$channel == channel],
    " suggested:", suggested[[channel]], "\n")

# ---- 4. Change one channel ----------------------------------------------------
cofactor <- suggested[[channel]]
if (is.na(cofactor)) cofactor <- 150     # nothing suggested: try a value
fb2 <- fb_tr_set_table(
  fb, data.frame(channel = channel, method = "asinh", params = cofactor)
)
print(fb_tr_get_table(fb2))              # only that channel changed
print(tail(fb2@histo, 1))                # the line added to the history

# ---- 5. Look at it: before / after ---------------------------------------------
x <- fb@exprs[[channel]]
op <- par(mfrow = c(1, 2))
hist(tr_apply(x, tab$method[tab$channel == channel],
              tab$params[tab$channel == channel]),
     breaks = 100, main = paste(channel, "- current"), xlab = "transformed")
hist(tr_apply(x, "asinh", cofactor), breaks = 100,
     main = paste(channel, "- cofactor", cofactor), xlab = "transformed")
par(op)

# the function stored in the flowBunch gives the same values
stopifnot(isTRUE(all.equal(fb2@options$transforms[[channel]](x),
                           tr_apply(x, "asinh", cofactor))))
cat("OK: the stored transformation matches the preview.\n")
