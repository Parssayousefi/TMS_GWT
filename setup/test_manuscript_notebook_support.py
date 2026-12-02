"""Verification checks for the R manuscript notebook and Word table checker."""
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from manuscript_notebook_support import (
    notebook_source_hash,
    read_docx_tables,
    verify_word_tables,
)

ROOT = Path(__file__).resolve().parents[1]
NB_PATH = ROOT / 'notebooks' / 'Manuscript_Analysis.ipynb'


class ManuscriptNotebookTests(unittest.TestCase):
    def test_execution_state_does_not_change_source_hash(self):
        nb = {'cells': [{'cell_type': 'code', 'source': ['print(1)\n'], 'outputs': []}]}
        digest = notebook_source_hash(nb)
        nb['cells'][0]['outputs'] = [{'output_type': 'stream', 'text': '1\n'}]
        self.assertEqual(digest, notebook_source_hash(nb))
        nb['cells'][0]['source'] = 'print(2)\n'
        self.assertNotEqual(digest, notebook_source_hash(nb))

    def test_verify_word_tables_matches_actual_manuscript_and_catches_mismatch(self):
        main_tables = read_docx_tables(ROOT / 'manuscript' / 'Manuscript.docx')
        supp_tables = read_docx_tables(ROOT / 'manuscript' / 'Supplement.docx')
        self.assertEqual(len(main_tables), 1)
        self.assertEqual(len(supp_tables), 4)

        tables = {
            'Table1': {'headers': main_tables[0][0], 'rows': main_tables[0][1:]},
            'TableS1': {'headers': supp_tables[0][0], 'rows': supp_tables[0][1:]},
            'TableS2': {'headers': supp_tables[1][0], 'rows': supp_tables[1][1:]},
            'TableS3': {'headers': supp_tables[2][0], 'rows': supp_tables[2][1:]},
            'TableS4': {'headers': supp_tables[3][0], 'rows': supp_tables[3][1:]},
        }
        records = verify_word_tables(ROOT, tables)
        self.assertEqual(len(records), 5)
        self.assertTrue(all(r['Status'].startswith('PASS') for r in records))

        bad_tables = json.loads(json.dumps(tables))
        bad_tables['TableS1']['rows'][0][1] = '+0.00 [0.00, 0.00]'
        with self.assertRaises(AssertionError):
            verify_word_tables(ROOT, bad_tables)

    def test_r_notebook_structure_and_syntax(self):
        nb = json.loads(NB_PATH.read_text(encoding='utf-8'))
        self.assertEqual(nb['nbformat'], 4)
        self.assertEqual(nb['metadata']['kernelspec']['name'], 'ir')
        self.assertTrue(nb['metadata']['manuscript_analysis']['canonical'])

        code_cells = [c for c in nb['cells'] if c['cell_type'] == 'code']
        self.assertEqual(len(code_cells), 14)
        for idx, cell in enumerate(nb['cells']):
            if idx > 0 and cell['cell_type'] == 'code':
                self.assertEqual(nb['cells'][idx - 1]['cell_type'], 'markdown')

        if shutil.which('Rscript') is None:
            self.skipTest('Rscript not installed')

        r_check = """
        library(jsonlite)
        nb <- fromJSON(Sys.getenv("NB_PATH"), simplifyVector = FALSE)
        for (c in nb$cells) {
          if (c$cell_type == "code") {
            parse(text = paste(unlist(c$source), collapse = ""))
          }
        }
        """
        proc = subprocess.run(
            ['Rscript', '-e', r_check],
            env={**dict(__import__('os').environ), 'NB_PATH': str(NB_PATH)},
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_r_statistical_functions_against_bruteforce(self):
        if shutil.which('Rscript') is None:
            self.skipTest('Rscript not installed')

        nb = json.loads(NB_PATH.read_text(encoding='utf-8'))
        setup_code = ''.join(nb['cells'][2]['source'])

        test_script = setup_code + """

        # 1. Verify .npy boolean mask reader against tracked HCP mask
        hcp <- read_npy_bool(file.path(ROOT, "pipeline", "results", "group_analysis", "hcp", "rest", "hcp_rest_workspace_mask.npy"))
        stopifnot(length(hcp) == 454L, sum(hcp) == 235L)

        # 2. Verify paired contrast offset invariance
        df_p <- data.frame(
          subject = rep(c("a", "b"), each = 4),
          site    = rep(c("fro", "fro", "ctr", "ctr"), 2),
          task    = rep(c("restpre", "restpost"), 4),
          m       = c(0, 2, 0, 5, 1000, 1002, 1000, 1005),
          stringsAsFactors = FALSE
        )
        c_fro <- make_paired_contrasts(df_p, "m", c("b", "a"), "fro", subtract_control = FALSE)
        c_dif <- make_paired_contrasts(df_p, "m", c("b", "a"), "fro", subtract_control = TRUE)
        stopifnot(all.equal(as.numeric(c_fro), c(2, 2)) == TRUE)
        stopifnot(all.equal(as.numeric(c_dif), c(-3, -3)) == TRUE)

        # 3. Verify exact_max_t against explicit brute-force t.test over all 2^6 patterns
        X <- cbind(
          zero = rep(0, 6),
          a    = c(1, 2, 3, -1, 0.5, 4),
          b    = c(2, -1, 4, 3, 2.5, -2)
        )
        res_fast <- exact_max_t(X)
        signs_grid <- as.matrix(expand.grid(rep(list(c(-1, 1)), 6)))
        obs_t <- vapply(seq_len(ncol(X)), function(j) {
          if (all(X[, j] == 0)) 0 else abs(unname(t.test(X[, j])$statistic))
        }, numeric(1))
        null_t <- matrix(0, nrow = nrow(signs_grid), ncol = ncol(X))
        for (i in seq_len(nrow(signs_grid))) {
          Xs <- X * signs_grid[i, ]
          for (j in seq_len(ncol(X))) {
            null_t[i, j] <- if (all(Xs[, j] == 0)) 0 else abs(unname(t.test(Xs[, j])$statistic))
          }
        }
        exp_raw  <- colMeans(null_t >= matrix(obs_t, nrow = nrow(signs_grid), ncol = ncol(X), byrow = TRUE) - 1e-12)
        exp_fwer <- vapply(seq_len(ncol(X)), function(j) mean(apply(null_t, 1, max) >= obs_t[j] - 1e-12), numeric(1))
        stopifnot(max(abs(res_fast$p_exact - exp_raw)) < 1e-12)
        stopifnot(max(abs(res_fast$p_fwer  - exp_fwer)) < 1e-12)

        # Single-column edge case
        res_one <- exact_max_t(X[, "a", drop = FALSE])
        stopifnot(nrow(res_one) == 1L, abs(res_one$p_exact - res_one$p_fwer) < 1e-12)

        # 4. Verify freedman_lane_max_t against explicit lm() refits & nuisance invariance
        Z <- cbind(z1 = c(-2, -1, 0, 0, 1, 2), z2 = c(-1, 1, -1, 1, -1, 1))
        Y <- matrix(c(1, 3, -2, 4, 1, 2, 3, -1, 5, 2, -2, 4), ncol = 2)
        colnames(Y) <- c("y1", "y2")
        fl_res <- freedman_lane_max_t(Y, Z)
        Q <- qr.Q(qr(Z))
        E <- Y - Q %*% crossprod(Q, Y)
        Yhat <- Y - E
        t_obs_lm <- vapply(seq_len(2), function(j) abs(coef(summary(lm(Y[, j] ~ Z)))[1, "t value"]), numeric(1))
        null_lm <- matrix(0, nrow = nrow(signs_grid), ncol = 2)
        for (i in seq_len(nrow(signs_grid))) {
          Ys <- Yhat + E * signs_grid[i, ]
          for (j in seq_len(2)) {
            null_lm[i, j] <- abs(coef(summary(lm(Ys[, j] ~ Z)))[1, "t value"])
          }
        }
        fl_raw  <- colMeans(null_lm >= matrix(t_obs_lm, nrow = nrow(signs_grid), ncol = 2, byrow = TRUE) - 1e-10)
        fl_fwer <- vapply(1:2, function(j) mean(apply(null_lm, 1, max) >= t_obs_lm[j] - 1e-10), numeric(1))
        stopifnot(max(abs(fl_res$p_exact - fl_raw))  < 1e-12)
        stopifnot(max(abs(fl_res$p_fwer  - fl_fwer)) < 1e-12)

        # Nuisance invariance
        fl_shifted <- freedman_lane_max_t(Y + Z %*% matrix(c(20, -12, 7, 9), 2, 2), Z)
        stopifnot(max(abs(fl_res$estimate - fl_shifted$estimate)) < 1e-12)
        stopifnot(max(abs(fl_res$p_fwer   - fl_shifted$p_fwer))   < 1e-12)

        # 5. Verify p-value formatting
        stopifnot(identical(format_p(c(0.0004, 0.02107, 1.0)), c("< .001", ".021", "1.000")))
        cat("ALL_R_TESTS_PASSED\\n")
        """

        with tempfile.NamedTemporaryFile('w', suffix='.R', delete=False, encoding='utf-8') as tf:
            tf.write(test_script)
            tmp_path = Path(tf.name)
        try:
            proc = subprocess.run(
                ['Rscript', str(tmp_path)],
                cwd=ROOT,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                text=True,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr + '\n' + proc.stdout)
            self.assertIn('ALL_R_TESTS_PASSED', proc.stdout)
        finally:
            tmp_path.unlink(missing_ok=True)


if __name__ == '__main__':
    unittest.main()
