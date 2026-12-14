function [output, distance, stats] = inpaint(image, mask, radius)
%INPAINT Restore masked grayscale or RGB pixels by fast marching.
%   OUT = INPAINT(IMAGE, MASK, RADIUS) fills pixels for which MASK is true.
%   RADIUS (default 5) is the reconstruction neighborhood in pixels.
%   OUT preserves the input image class and all unmasked pixels.
%   [OUT, DISTANCE, STATS] also returns the signed arrival-time field and
%   the number of reconstructed pixels. DISTANCE is zero on the known
%   boundary, positive inside the mask, and negative outside it.
%
%   Telea-inspired weighted reconstruction; no Image Processing Toolbox
%   required. See README for the method and limitations.

if nargin < 3 || isempty(radius), radius = 5; end
validateattributes(image, {'numeric','logical'}, {'real','finite','nonempty'});
validateattributes(radius, {'numeric'}, {'real','finite','scalar','integer','positive'});
if ndims(image) > 3 || ~ismember(size(image,3), [1 3])
    error('inpaint:InvalidImage', 'Image must be grayscale or RGB.');
end
if ~(isnumeric(mask) || islogical(mask)) || ~isreal(mask) || ...
        ~ismatrix(mask) || any(~isfinite(mask(:))) || ...
        ~isequal(size(mask), [size(image,1), size(image,2)])
    error('inpaint:InvalidMask', 'Mask must be a finite 2D array matching image height and width.');
end
mask = mask ~= 0;
output = image;
distance = zeros(size(mask));
stats = struct('filledPixels', 0, 'radius', radius);
if ~any(mask(:)), return; end
if all(mask(:))
    error('inpaint:FullMask', 'At least one known pixel is required.');
end

% Known pixels adjacent to the hole form the zero-distance contour.
boundary = ~mask & conv2(double(mask), [0 1 0; 1 0 1; 0 1 0], 'same') > 0;
[inside, order] = fast_marching(mask, boundary, inf);
[outside, ~] = fast_marching(~mask & ~boundary, boundary, 2*radius);
distance = inside;
distance(~mask) = -outside(~mask);
% Beyond the reconstruction neighborhood, the negative distance is capped.
distance(~mask) = max(distance(~mask), -2*radius);

working = double(image);
known = ~mask;
[h,w,c] = size(working);
[dy,dx] = ndgrid(-radius:radius, -radius:radius);
keep = dy.^2 + dx.^2 <= radius^2 & (dy ~= 0 | dx ~= 0);
dy = dy(keep); dx = dx(keep);
lengths = hypot(dy,dx);
for step = 1:numel(order)
    [y,x] = ind2sub([h,w], order(step));
    yy = y + dy; xx = x + dx;
    valid = yy>=1 & yy<=h & xx>=1 & xx<=w;
    ids = sub2ind([h,w], yy(valid), xx(valid));
    available = known(ids);
    ids = ids(available);
    offsetsY = dy(valid); offsetsY = offsetsY(available);
    offsetsX = dx(valid); offsetsX = offsetsX(available);
    rr = lengths(valid); rr = rr(available);
    if isempty(ids)
        error('inpaint:NoSupport', 'No accepted neighbor at pixel (%d,%d).',y,x);
    end
    [gy,gx] = distance_gradient(distance,y,x);
    directional = abs(offsetsY*gy + offsetsX*gx)./rr;
    directional = max(directional, 1e-6);
    neighborDistance = distance(ids);
    level = 1 ./ (1 + abs(neighborDistance(:)-distance(y,x)));
    weights = directional .* level ./ rr.^2;
    weights = weights / sum(weights);
    for channel = 1:c
        values = working(ids + (channel-1)*h*w);
        working(y,x,channel) = sum(weights(:) .* values(:));
    end
    known(y,x) = true;
end
if ~all(known(:))
    error('inpaint:Incomplete', 'The front did not reach every masked pixel.');
end
output = cast(working, 'like', image);
stats.filledPixels = numel(order);
end

function [gy,gx] = distance_gradient(d,y,x)
% Centered differences internally; one-sided differences at image edges.
[h,w] = size(d);
lo = max(1,y-1); hi = min(h,y+1);
gy = (d(hi,x)-d(lo,x))/max(1,hi-lo);
lo = max(1,x-1); hi = min(w,x+1);
gx = (d(y,hi)-d(y,lo))/max(1,hi-lo);
end


