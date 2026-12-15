## --- 1D Histograms
    n = 10000
    a = rand(n)
    h = histcounts(a, 0:0.1:1)
    @test h == histcounts(a, 0, 1, 10)
    @test isa(h, Array{Int64,1})
    @test length(h) == 10
    @test sum(h) == n

    @test histcounts(1:100,0:10:100) == fill(10,10)
    @test histcounts(1:100,0:10:100, normalize=true) == fill(0.01,10)
    @test histcounts(1:100,0,100,10) == fill(10,10)
    @test histcounts(1:100.,0.,100.,10) == fill(10,10)
    @test histcounts(1:100.,0.,100.,10, normalize=true) == fill(0.01,10)

    N, bin = histcountindices(1:100,0:10:100)
    @test N == fill(10,10)
    @test bin == vec(repeat((1:10)', 10, 1))

    # Test results and warnings when N is too small to hold results
    @test_throws AssertionError histcounts!(zeros(5), 1:100 ,0:10:100)
    @test_throws AssertionError histcounts!(zeros(5), 1:100. ,0:10:100)
    @test_throws AssertionError NaNStatistics.histcountindices!(zeros(5), zeros(100), 1:100. ,0:10:100)

## --- 2D histograms

    x = y = 0.5:9.5
    xedges = yedges = 0:10
    N = histcounts(x,y,xedges,yedges)
    @test N == I(10)
    N = histcounts(x,y,xedges,yedges, normalize=true)
    @test N == I(10)./10

    # Test results and warnings when N is too small to hold results
    @test_throws AssertionError histcounts!(zeros(5,10), x, y, xedges, yedges)
    @test_throws AssertionError histcounts!(zeros(10,5), x, y, xedges, yedges)

@testset "Descending histogram edges" begin
    values = [0, 0.5, 1, 2, 2.5, 2.5, 3, NaN, 4]
    edges = 3:-1:0
    expected = [3, 1, 2]
    @test histcounts(values, edges) == expected
    @test histcounts(values, 3, 0, 3) == expected
    @test histcountindices(values, edges) == (expected, [0, 3, 3, 2, 1, 1, 1, 0, 0])
    @test histcounts(values, edges; normalize=true) ≈ expected ./ sum(expected)

    counts = [10, 20, 30]
    bins = fill(-1, length(values))
    @test histcounts!(counts, values, edges) === counts
    @test counts == [13, 21, 32]
    NaNStatistics.histcountindices!(counts, bins, values, edges)
    @test counts == [16, 22, 34]
    @test bins == [-1, 3, 3, 2, 1, 1, 1, -1, -1]

    x = [1, 1, 3, 5, 5, 5, 6, 0, 2]
    y = [-0.5, 0.5, -0.5, 0.5, 0.5, 0.5, 1, 0, 0]
    ascending = [2 1 0; 1 0 4]
    for (xe, columns) in ((0:2:6, 1:3), (6:-2:0, 3:-1:1)),
        (ye, rows) in ((-1:1, 1:2), (1:-1:-1, 2:-1:1))
        expected2d = ascending[rows, columns]
        @test histcounts(x, y, xe, ye) == expected2d
        density = histcounts(x, y, xe, ye; normalize=true)
        @test density ≈ expected2d ./ 16
        @test sum(density) * abs(step(xe) * step(ye)) ≈ 1
        seed = reshape(collect(1:6), 2, 3)
        dest = copy(seed)
        @test histcounts!(dest, x, y, xe, ye) === dest
        @test dest == seed + expected2d
    end
end

## --- Statistics on histograms

    a = randn(10000) * 1.2
    @test nanmean(a) ≈ mean(a)
    @test nanvar(a) ≈ var(a)
    @test nanstd(a) ≈ std(a)
    @test nanskewness(a) ≈ skewness(a)
    @test nankurtosis(a) ≈ kurtosis(a)

    # Historam form
    binedges = -10:0.1:10
    bincenters = (binedges[1:end-1] + binedges[2:end])/2        
    h = histcounts(a, binedges)
    @test histmean(h, bincenters) ≈ mean(a) atol = 0.02
    @test histvar(h, bincenters) ≈ var(a) atol = 0.02
    @test histstd(h, bincenters) ≈ std(a) atol = 0.02
    @test histskewness(h, bincenters) ≈ skewness(a) atol = 0.02
    @test histkurtosis(h, bincenters) ≈ kurtosis(a) atol = 0.02
    lh = log.(h)
    @test histmeanexp(lh, bincenters) ≈ mean(a) atol = 0.05
    @test histvarexp(lh, bincenters) ≈ var(a) atol = 0.05
    @test histstdexp(lh, bincenters) ≈ std(a) atol = 0.05

    # PDF form
    n = pdf.(Normal(0,1), bincenters)
    @test histmean(n, bincenters) ≈ 0 atol = 1e-6
    @test histstd(n, bincenters, corrected=false) ≈ 1 atol = 1e-6
    ln = logpdf.(Normal(0,1), bincenters)
    @test histmeanexp(ln, bincenters) ≈ 0 atol = 1e-6
    @test histstdexp(ln, bincenters, corrected=false) ≈ 1 atol = 1e-6

    # PDF form, wider range of bins
    binedges = -20:0.1:20
    bincenters = (binedges[1:end-1] + binedges[2:end])/2
    n = pdf.(Normal(1,2), bincenters)
    @test histmean(n, bincenters) ≈ 1 atol = 1e-6
    @test histvar(n, bincenters, corrected=false) ≈ 4 atol = 1e-3
    @test histstd(n, bincenters, corrected=false) ≈ 2 atol = 2e-6
    @test histskewness(n, bincenters, corrected=false) ≈ 0 atol = 2e-6
    @test histkurtosis(n, bincenters, corrected=false) ≈ 0 atol = 2e-6
    ln = logpdf.(Normal(1,2), bincenters)
    @test histmeanexp(ln, bincenters) ≈ 1 atol = 1e-6
    @test histvarexp(ln, bincenters, corrected=false) ≈ 4 atol = 1e-3
    @test histstdexp(ln, bincenters, corrected=false) ≈ 2 atol = 2e-6

    # Check invariance to rescaling
    n = pdf.(Normal(1,2), bincenters)
    @test histmean(n * 1000, bincenters) ≈ 1 atol = 1e-6
    @test histvar(n * 1000, bincenters, corrected=false) ≈ 4 atol = 1e-3
    @test histstd(n * 1000, bincenters, corrected=false) ≈ 2 atol = 2e-6
    @test histskewness(n * 1000, bincenters, corrected=false) ≈ 0 atol = 2e-6
    @test histkurtosis(n * 1000, bincenters, corrected=false) ≈ 0 atol = 2e-6
    ln = logpdf.(Normal(1,2), bincenters)
    @test histmeanexp(ln .+ 1000, bincenters) ≈ 1 atol = 1e-6
    @test histvarexp(ln .+ 1000, bincenters, corrected=false) ≈ 4 atol = 1e-3
    @test histstdexp(ln .+ 1000, bincenters, corrected=false) ≈ 2 atol = 2e-6

## --- End of File
