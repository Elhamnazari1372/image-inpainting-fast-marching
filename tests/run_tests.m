function run_tests()
%RUN_TESTS Core numerical and input-validation regression tests.
root = fileparts(fileparts(mfilename('fullpath')));
addpath(root);
% Known pixels are unchanged, masked pixels retain constant intensity.
image = uint8(ones(18,20,3)*127);
mask = false(18,20); mask(5:13,6:15) = true;
damaged = image; damaged(repmat(mask,1,1,3)) = 0;
[out,d,stats] = inpaint(damaged,mask,3);
assert(isequal(out,image)); assert(isa(out,'uint8'));
assert(stats.filledPixels==nnz(mask));
assert(all(d(mask)>0)); assert(all(isfinite(d(:))));
% Holes touching an image edge and grayscale data.
image = ones(15,18)*0.42; mask = false(size(image)); mask(1:5,1:6)=true;
damaged=image; damaged(mask)=0;
out=inpaint(damaged,mask,2);
assert(max(abs(out(:)-image(:)))<1e-12);
assert(isequal(out(~mask),damaged(~mask)));
% No-op mask and one-dimensional image.
assert(isequal(inpaint(image,false(size(image))),image));
assert(max(abs(inpaint([1 0 0 1],[0 1 1 0],1)-1))<1e-12);
% Reject invalid inputs.
try
    inpaint(image,true(size(image))); error('test:MissingError','Expected failure.');
catch e
    assert(strcmp(e.identifier,'inpaint:FullMask'));
end
try
    inpaint(image,false(3,3)); error('test:MissingError','Expected failure.');
catch e
    assert(strcmp(e.identifier,'inpaint:InvalidMask'));
end
% Numerical FMM monotonicity and distance along a straight front.
domain=true(8,8); seeds=false(8,8); seeds(:,1)=true; domain(:,1)=false;
[d,order]=fast_marching(domain,seeds,inf);
assert(all(diff(d(order))>=-1e-12));
assert(max(abs(d(:)-reshape(repmat(0:7,8,1),[],1)))<1e-12);
fprintf('All inpainting tests passed.\n');
end
