function run_all_tests()
addpath(fileparts(fileparts(mfilename('fullpath'))));
T={@test_unconstrained,@test_boundary_optimum,@test_discontinuous,@test_equality_target,@test_failure_fallback,@test_log_parseable,@test_antistall_contract};
for k=1:numel(T),fprintf('RUN %s\n',func2str(T{k}));T{k}();end;fprintf('ALL TESTS PASS\n');
end
