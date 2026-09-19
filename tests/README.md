# Local software tests

Install the built wheel first. Run python tests/smoke.py --examples examples --out smoke_output. --report additionally renders one real CRC report. It needs report extras; it does not download GEO or fit R models. Hand-defined tie assertions and controlled mutations are software fixtures, not biological cohorts.

The optional full contract suite uses CROSSMET_TEST_EXAMPLES pointing at examples and CROSSMET_TEST_REPORT at a new JSON output; run python tests/test_contract.py. Set TMP/TEMP/TMPDIR to your own writable location. Scientific answer tables used for release regression are held outside normal input bundles, not read by run.
