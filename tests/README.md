# Check an installation

From the repository or extracted examples directory, use the Python interpreter in the installed environment. Run `python tests/smoke.py --examples examples --out smoke_output`. Add `--report` to render the CRC report. Choose a new output directory for each run.

For the input validation tests, set `CROSSMET_TEST_EXAMPLES` to the absolute path of `examples/` and `CROSSMET_TEST_REPORT` to a writable JSON file path. Then run `python tests/test_contract.py`. These tests use temporary copies of the examples and run offline.
