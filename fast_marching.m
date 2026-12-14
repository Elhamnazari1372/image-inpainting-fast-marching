function [dist, order] = fast_marching(domain, seeds, maxDistance)
%FAST_MARCHING First-order Eikonal solver with a binary min-heap.
% DOMAIN identifies cells to propagate into, SEEDS accepted distance-zero
% cells. The optional distance limit bounds the outside marching pass.
% Trial values are decreased whenever an accepted neighbor improves them;
% stale heap entries are ignored. Only accepted values enter the solver.

if nargin < 3, maxDistance = inf; end
[h,w] = size(domain);
dist = inf(h,w);
accepted = logical(seeds);
dist(accepted) = 0;
order = zeros(nnz(domain),1);
count = 0;
heapIds = zeros(max(16,nnz(domain)),1);
heapValues = inf(size(heapIds));
heapSize = 0;
seedIds = find(seeds);
for k = 1:numel(seedIds)
    update_neighbors(seedIds(k));
end
while heapSize > 0
    [id,value] = pop();
    if accepted(id) || value ~= dist(id), continue; end
    if value > maxDistance, break; end
    accepted(id) = true;
    count = count + 1;
    order(count) = id;
    update_neighbors(id);
end
order = order(1:count);

    function update_neighbors(id)
        [y,x] = ind2sub([h,w],id);
        near = [y-1,x; y+1,x; y,x-1; y,x+1];
        for j = 1:4
            ny = near(j,1); nx = near(j,2);
            if ny<1 || ny>h || nx<1 || nx>w, continue; end
            q = sub2ind([h,w],ny,nx);
            if ~domain(q) || accepted(q), continue; end
            a = min(accepted_distance(ny-1,nx),accepted_distance(ny+1,nx));
            b = min(accepted_distance(ny,nx-1),accepted_distance(ny,nx+1));
            v = min(a,b)+1;
            if isfinite(a) && isfinite(b) && abs(a-b)<1
                v = (a+b+sqrt(max(0,2-(a-b)^2)))/2;
            end
            if v < dist(q)
                dist(q) = v;
                push(q,v);
            end
        end
    end

    function v = accepted_distance(y,x)
        v = inf;
        if y>=1 && y<=h && x>=1 && x<=w && accepted(y,x)
            v = dist(y,x);
        end
    end

    function push(id,value)
        heapSize = heapSize+1;
        if heapSize > numel(heapIds)
            heapIds(2*numel(heapIds)) = 0;
            heapValues(2*numel(heapValues)) = inf;
        end
        j = heapSize;
        while j>1
            parent = floor(j/2);
            if heapValues(parent)<=value, break; end
            heapIds(j) = heapIds(parent);
            heapValues(j) = heapValues(parent);
            j = parent;
        end
        heapIds(j) = id; heapValues(j) = value;
    end

    function [id,value] = pop()
        id = heapIds(1); value = heapValues(1);
        lastId = heapIds(heapSize); lastValue = heapValues(heapSize);
        heapSize = heapSize-1;
        if heapSize==0, return; end
        j = 1;
        while 2*j<=heapSize
            child = 2*j;
            if child+1<=heapSize && heapValues(child+1)<heapValues(child)
                child = child+1;
            end
            if lastValue<=heapValues(child), break; end
            heapIds(j) = heapIds(child); heapValues(j) = heapValues(child);
            j = child;
        end
        heapIds(j) = lastId; heapValues(j) = lastValue;
    end
end
