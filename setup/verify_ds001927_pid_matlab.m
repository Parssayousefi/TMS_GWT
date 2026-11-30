% Bounded new-cohort verification, using unchanged original PhiIDFull.
root='D:/projects/TMS_GWT';
addpath(fullfile(root,'reruns','ds001927_20261126','pipeline','docs','luppi_supps','software','MMI_PhiID'));
assert(exist('validation_folder','var')==1,'Explicit verification folder required');
d=load(fullfile(validation_folder,'input.mat'));
actual=zeros(size(d.expected));
timer=tic;
for k=1:numel(d.vectors)
    a=PhiIDFull(d.vectors{k},d.lags(k));
    for j=1:numel(d.atom_names)
        actual(k,j)=a.(d.atom_names{j});
    end
end
elapsed=toc(timer);
error_max=max(abs(actual-d.expected),[],'all');
assert(all(isfinite(actual),'all') && error_max<2e-8,'Python/MATLAB atom mismatch');
save(fullfile(validation_folder,'output.mat'),'actual','error_max','elapsed');
fprintf('Original MATLAB parity passed: %d cases, max error %.4g nats, %.2f seconds\n',size(actual,1),error_max,elapsed);
