function run_demo(outputDir)
%RUN_DEMO Generate a reproducible synthetic RGB restoration example.
if nargin < 1, outputDir = fullfile(fileparts(mfilename('fullpath')), 'examples'); end
if ~exist(outputDir,'dir'), mkdir(outputDir); end
[x,y] = meshgrid(linspace(0,1,192),linspace(0,1,144));
truth = cat(3, 0.15+0.75*x, 0.1+0.75*y, 0.2+0.65*(x+y)/2);
% Add smooth circular color features and a thin diagonal stripe.
spot = exp(-((x-0.30).^2+(y-0.63).^2)/0.025);
truth(:,:,1) = min(1,truth(:,:,1)+0.22*spot);
truth(:,:,3) = min(1,truth(:,:,3)+0.25*spot);
mask = abs(y-(0.18+0.65*x))<0.018 | ((x-0.72).^2+(y-0.28).^2<0.035^2);
damaged = truth;
for c = 1:3
    plane = damaged(:,:,c); plane(mask) = 0; damaged(:,:,c) = plane;
end
restored = inpaint(damaged,mask,5);
imwrite(truth, fullfile(outputDir,'reference.png'));
imwrite(damaged, fullfile(outputDir,'damaged.png'));
imwrite(mask, fullfile(outputDir,'mask.png'));
imwrite(restored, fullfile(outputDir,'restored.png'));
imwrite([truth damaged restored], fullfile(outputDir,'comparison.png'));
selected = repmat(mask,1,1,3);
rmse = sqrt(mean((truth(selected)-restored(selected)).^2));
fprintf('Masked pixels: %d; masked RMSE: %.6f; PSNR: %.2f dB\n',nnz(mask),rmse,-20*log10(rmse));
end

