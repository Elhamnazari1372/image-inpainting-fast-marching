function output = inpaint_file(inputPath, maskPath, outputPath, radius)
%INPAINT_FILE Restore a disk image using a nonzero (white) hole mask.
if nargin < 4, radius = 5; end
image = imread(inputPath);
maskImage = imread(maskPath);
if ndims(maskImage)>2
    maskImage = any(maskImage~=0,3);
end
output = inpaint(image, maskImage~=0, radius);
if nargin >= 3 && ~isempty(outputPath)
    imwrite(output, outputPath);
end
end
