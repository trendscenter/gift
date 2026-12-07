% Only works on Mac or linux
% Cyrus 120626
% example: results = runtests('test_icatb_bids_sessions')
function tests = test_icatb_bids_sessions
    tests = functiontests(localfunctions);
end

function test_icatb_bids_sessions_inner(testCase)
    [dir_ref, ~]=fileparts(which('gift'));
    [dir_ref, fileName]=fileparts(dir_ref);
    dirdest =[dir_ref filesep 'tests/data/test_icatb_batch_sessions'];
    cd(dirdest);

    % Run the test script
    icatb_batch_file_run('input_nmark_sess.m'); 
    % after script the dir is changed to output dir (tempdir)

    % Output dir
    s_dir_tmp = tempdir;
    outputDir = [s_dir_tmp filesep 'out_test_icatb_nmark_sessions'];
    cd(outputDir);

    % batch prefix should be nmarkrsn, yielding nmarkrsn_ica_br1.mat
    load('nmarksess_ica_c3-2.mat', 'ic', 'tc'); % reading struct compSet
    
    % Verify results
    match = load([dirdest filesep 'nmarksess_ica_c3-2.mat'], 'ic', 'tc'); 
    verifyLessThan(testCase, abs(sum(sum(abs(ic - match.ic)))), 1e-10);
    verifyLessThan(testCase, abs(sum(sum(abs(tc - match.tc)))), 1e-10);

    disp('List of files generated from Neuromark of 3 subjects with 2 sessions')
    dir(outputDir)
end