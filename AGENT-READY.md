# Agent-Ready Package Standard 1.0

## Part 1

| rule | status | proof |
| --- | --- | --- |
| NET-01 | obeys | `tests/test_agent_ready_proofs.py::test_net_01_core_runs_without_network` |
| NET-02 | obeys | `tests/test_agent_ready_proofs.py::test_net_02_core_does_not_import_fetch` |
| NET-03 | obeys | `tests/test_agent_ready_proofs.py::test_net_03_downloads_pin_https_size_and_digest` |
| NET-04 | obeys | `tests/test_agent_ready_proofs.py::test_net_04_failed_download_leaves_no_file_and_present_file_skips_request` |
| RES-01 | obeys | `tests/test_agent_ready_proofs.py::test_res_01_readers_accept_explicit_paths` |
| RES-02 | obeys | `tests/test_agent_ready_proofs.py::test_res_02_core_does_not_search_home_cache_or_cwd` |
| RES-03 | obeys | `tests/test_agent_ready_proofs.py::test_res_03_from_directory_lists_found_files_in_errors` |
| RES-04 | obeys | `tests/test_agent_ready_proofs.py::test_res_04_reference_rejects_mismatched_builds_naming_both_files` |
| RES-05 | obeys | `tests/test_agent_ready_proofs.py::test_res_05_registry_and_cli_list_all_resource_fields` |
| ENV-01 | obeys | `tests/test_agent_ready_proofs.py::test_env_01_works_with_read_only_install_directory` |
| ENV-02 | obeys | `tests/test_agent_ready_proofs.py::test_env_02_core_writes_no_files_with_read_only_resources` |
| ENV-03 | obeys | `tests/test_agent_ready_proofs.py::test_env_03_plot_cache_uses_mplconfigdir` |
| ENV-04 | obeys | `tests/test_agent_ready_proofs.py::test_env_04_unwritable_plot_cache_names_mplconfigdir` |
| ENV-05 | obeys | `tests/test_agent_ready_proofs.py::test_env_05_core_bans_runtime_install_and_subprocess` |
| ENV-06 | obeys | `src/seedmatch/guide.md#installation-environment-and-threads` |
| ENV-07 | obeys | `tests/test_agent_ready_proofs.py::test_env_07_pool_width_obeys_cpu_quota_and_affinity` |
| ENV-08 | obeys | `tests/test_agent_ready_proofs.py::test_env_08_does_not_change_thread_limit_variables` |
| REQ-01 | obeys | `src/seedmatch/guide.md#requirements-and-cost` |
| REQ-02 | obeys | `src/seedmatch/guide.md#requirements-and-cost` |
| REQ-03 | obeys | `tests/test_agent_ready_proofs.py::test_req_03_hard_limits_reject_values_above_bound` |
| REQ-04 | obeys | `tests/test_agent_ready_proofs.py::test_req_04_match_distances_rows_match_quadratic_formula` |
| REQ-05 | obeys | `tests/test_agent_ready_proofs.py::test_req_05_e_value_null_allocates_before_first_draw` |
| ERR-01 | obeys | `tests/test_agent_ready_proofs.py::test_err_01_all_package_errors_subclass_seedmatch_error` |
| ERR-02 | obeys | `tests/test_agent_ready_proofs.py::test_err_02_messages_name_input_bad_value_and_expected_value` |
| ERR-03 | obeys | `tests/test_agent_ready_proofs.py::test_err_03_enum_errors_list_each_member` |
| ERR-04 | obeys | `tests/test_agent_ready_proofs.py::test_err_04_absent_files_raise_file_not_found_with_path` |
| ERR-05 | obeys | `tests/test_agent_ready_proofs.py::test_err_05_checks_run_at_boundary_before_work` |
| ERR-06 | obeys | `tests/test_agent_ready_proofs.py::test_err_06_silent_wrong_inputs_raise_input_error` |
| ERR-07 | obeys | `tests/test_agent_ready_proofs.py::test_err_07_missing_plot_extra_names_the_fix` |
| ERR-08 | obeys | `tests/test_agent_ready_proofs.py::test_err_08_error_lists_cap_at_20_with_remaining_count` |
| OUT-01 | obeys | `tests/test_agent_ready_proofs.py::test_out_01_library_calls_write_nothing_to_streams` |
| OUT-02 | obeys | `tests/test_agent_ready_proofs.py::test_out_02_warnings_use_seedmatch_warning_and_caller_line` |
| OUT-03 | obeys | `tests/test_agent_ready_proofs.py::test_out_03_warnings_emit_once_per_call` |
| OUT-04 | obeys | `tests/test_agent_ready_proofs.py::test_out_04_output_size_does_not_grow_with_input` |
| OUT-05 | not applicable | Library functions produce no progress output; they write nothing to standard output or standard error. |
| OUT-06 | obeys | `tests/test_agent_ready_proofs.py::test_out_06_cli_writes_documented_lines_and_stderr_messages` |
| DOC-01 | obeys | `tests/test_agent_ready_proofs.py::test_doc_01_installed_package_holds_reference_docs` |
| DOC-02 | obeys | `tests/test_agent_ready_proofs.py::test_doc_02_installed_docs_reference_only_installed_files` |
| DOC-03 | obeys | `tests/test_agent_ready_proofs.py::test_doc_03_each_public_symbol_has_own_docstring` |
| DOC-04 | obeys | `tests/test_readme.py::test_readme_example_gives_the_r_report` |
| DOC-05 | obeys | `tests/test_package.py::test_each_divergence_id_is_unique_and_has_a_test` |
| DOC-06 | obeys | `tests/test_r_map.py::test_each_exported_r_function_has_a_row_of_the_r_map` |
| API-01 | obeys | `tests/test_agent_ready_proofs.py::test_api_01_calls_depend_only_on_explicit_arguments` |
| API-02 | obeys | `tests/test_agent_ready_proofs.py::test_api_02_random_functions_require_rng_and_are_reproducible` |
| API-03 | obeys | `tests/test_agent_ready_proofs.py::test_api_03_options_are_typed_frozen_dataclasses` |
| API-04 | obeys | `tests/test_agent_ready_proofs.py::test_api_04_compute_is_separate_from_plot_and_plot_writes_no_file` |
