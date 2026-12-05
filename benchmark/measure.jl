using Printf, Statistics

function measure(f, label; samples=7)
    f() # Warm the method before measuring.
    times = Float64[]
    allocations = Int[]
    for _ in 1:samples
        GC.gc(false)
        sample = @timed f()
        push!(times, sample.time)
        push!(allocations, sample.bytes)
    end
    @printf("%-38s %10.4f ms  %10d bytes\n", label, 1000median(times), Int(median(allocations)))
end
