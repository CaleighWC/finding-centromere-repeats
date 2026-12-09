# This script defines functions. Some of the functions are based on ones found
# in my prior script, create_interval_lists.jl from the GBS-process repo.

# This script defines functions and uses them to create separate lists
# of intervals to submit to gatk. This is done so that the large contigs
# can run alone and the smaller contigs will be put into groups roughly
# the size of the large contigs as a way of efficiently paralellizing gatk.

# Clean file to only have entries about contigs, not other data

function clean_dict_file(dict_file)

    contigs = fill(false, length(dict_file))

    for (index, line) in pairs(dict_file)
        if startswith(line, "@SQ")
            contigs[index] = true
        end
    end

    dict_with_only_contigs = dict_file[contigs]

    return dict_with_only_contigs

end

# Extract contig name from each line  

function contig_names_from_dict(dict_file)

    dict_file = clean_dict_file(dict_file)

    contig_names = Vector{String}(undef, length(dict_file))

    for (index, line) in pairs(dict_file)
        if startswith(line, "@SQ")
            new_name = split(split(line, "\t")[2], ":")[2]
            contig_names[index] = new_name
        end
    end

    return contig_names

end

# Extract contig length from each line

function contig_lengths_from_dict(dict_file)

    dict_file = clean_dict_file(dict_file)

    contig_lengths = Vector{Int}(undef, length(dict_file))

    for (index, line) in pairs(dict_file)
        if startswith(line, "@SQ")
            new_length = split(split(line, "\t")[3], ":")[2]
            contig_lengths[index] = parse(Int, new_length)
        end
    end

    return contig_lengths

end

# Extract contig names and lengths at once from the dict as a tuple

function contig_names_and_lengths_from_dict(dict_file)

    dict_file = clean_dict_file(dict_file)

    contig_names = Vector{String}(undef, length(dict_file))
    contig_lengths = Vector{Int}(undef, length(dict_file))

    for (index, line) in pairs(dict_file)
        if startswith(line, "@SQ")
            contig_names[index] = split(split(line, "\t")[2], ":")[2]
            contig_lengths[index] = parse(Int, split(split(line, "\t")[3], ":")[2])
        end
    end

    return contig_names, contig_lengths

end

# Sort the contig names, keeping them with lengths and returning as a tuple
function sort_contigs_desc_by_length(contig_names, contig_lengths)
    permutation = sortperm(contig_lengths, rev=true)
    new_contig_names = contig_names[permutation]
    new_contig_lengths = contig_lengths[permutation]
    return new_contig_names, new_contig_lengths
end

# Make interval name from name and length
function interval_from_contig(contig_name, contig_length)
    interval = contig_name * ":" * "1" * "-" * string(contig_length)
    return interval
end

# Sort contigs into bins the size of the largest chromosome
function bins_from_lengths(sorted_contig_lengths)

    # Which bin each contig is sorted into (0 is not a real bin)
    bin_addresses = fill(0, length(sorted_contig_lengths))

    # The max bin size allowed is the size of the largest chromosome
    bin_max_size = sorted_contig_lengths[1]

    # Keeping track of how many bins were assigned
    total_bin_count = 0

    # Keeping track of bin sums
    bin_sums = Vector{Int}()

    # Actual sorting
    for (contig_index, length) in pairs(sorted_contig_lengths)

        placed = false

        for i in 1:total_bin_count

            if ( bin_sums[i] + length ) <= bin_max_size
                bin_addresses[contig_index] = i 
                placed = true
                bin_sums[i] = bin_sums[i] + length
                break # Stop loop over bins if item fits in this bin
            end

        end

        # Make a new bin for things that weren't placed in an existing one
        if placed == false
    
            # Add a bin for the item
            total_bin_count = total_bin_count + 1
            # The most recent bin is used for the item
            bin_addresses[contig_index] = total_bin_count
            push!(bin_sums, length)

        end

    end

    return bin_addresses

end

# Bigger function to get intervals from contigs
function intervals_batched_from_dict(dict_file, outdir)

    names, lengths =  contig_names_and_lengths_from_dict(dict_file)

    names, lengths = sort_contigs_desc_by_length(names, lengths)

    bin_addresses = bins_from_lengths(lengths)

    # Make sure output directory exists  
    mkpath(outdir) 
    
    	# Make sure files are empty and write to manifest of interval lists
	
	manifestpath = joinpath(outdir, "lists_manifest.txt")
	manifestfile = open(manifestpath, "w")

        for i in 1:maximum(bin_addresses)
            
	    txtfilename = "intervals_$(i).list"
            txtfilepath = joinpath(outdir, txtfilename)
            txtfile = open(txtfilepath, "w")
            close(txtfile) # Just opening in write mode and immediately closing to clear
	    write(manifestfile, "$(txtfilename)\n")

        end

	close(manifestfile)

        # Append intervals to correct file according to their bin address
        for (index, name) in pairs(names)

            txtfilepath = joinpath(outdir, "intervals_$(bin_addresses[index]).list")
            txtfile = open(txtfilepath, "a")
            write(txtfile, "$(interval_from_contig(name, lengths[index]))\n")
            close(txtfile)

        end 

end

# This is where the script actually running the functions starts!!

# Read dict file
dict_file = readlines("GW2022ref.dict")
output_dir_path = "."

# Run intervals function to create interval list files (It calls
# the other functions.)
intervals_batched_from_dict(dict_file, output_dir_path)

function rows_from_dict(dict_file;
                        # row_length less than the length of the largest
                        # single contig will cause the row length to be
                        # the same as that largest contig. (Put another way,
                        # the minimum length rows will actually be is the
                        # length of the longest contig.)
                        row_length::Int64 = 0)

    contig_names, contig_lengths = contig_names_and_lengths_from_dict(dict_file)
    sorted_contig_names, sorted_contig_lengths = sort_contigs_desc_by_length(contig_names, contig_lengths)
    bins = bins_from_lengths(sorted_contig_lengths)
    return sorted_contig_names, sorted_contig_lengths, bins
end

sorted_contig_names, sorted_contig_lengths, bins = rows_from_dict(dict_file)


# Fake data for line plot
data = rand.(sorted_contig_lengths)
# Fake data for density plot
data2 = []
for length in sorted_contig_lengths
    push!(data2, rand(5000).*length)
end

# Function to quickly window the density measurements to make plotting easier
# Input is a vector for density data for a single chromosome, not the multi-
# chromosome list of density data. 
# Actually, I realized this approach I've started is more for the line data. 
# Density requires another approach. 
function windowed_values(density_data; winsize = 100000)

    uplim = length(density_data)
    win_starts = 1:winsize:uplim

    win_data = []

    for (i, start) in enumerate(win_starts)

        # Get the theoretical final base of this window 
        win_may_end = start+(winsize-1)

        # Check if win_end is less than the total length and adjust the end of
        the range accordingly
        if win_may_end <= uplim
            win_real_end = win_may_end
        elseif win_may_end >> uplim
            win_real_end = uplim
        end

    end

end

# This is a quick and dirty(?) way to window the density data, where each
# "event" is simply moved to the closest bin of bases containing the base
# where it actually occurs. It operates on a single vector of density data, 
# where each entry in the vector is the bp position of an "event" of interest 
# in the genome. This way of handling the data doesn't get rid of any events
# or turn them into average coverages per base. 
function windowed_density(density_data; winsize = 100000)
    # Divide the data by the window size
    div_data = density_data ./ winsize
    # Round the data to an integer. There is no bin 0, Bin 1 is 0-winsize, etc
    return (round.(Ref(Int), div_data)) .+ 1
end

# Test windowed density

windowed_density(data2[1])



using CairoMakie

function plot_chromosome_data(contig_names, contig_lengths, rows, data1, data2;
                                width_constant=5,
                                xtickstep=20)

    f = Figure(size = (1000,1000))

# Make an empty vector to store axis objects created in the loop
# Not needed for now
# axs = []

# Make a vector full of 0s with an entry for each row that will exist. This
# will be used to keep track of which position in the row a given chromosome
# is. 
placeinrow = fill(0, length(unique(rows)))

    for (i, name) in enumerate(contig_names)

        # Increment the placeinrow entry for this chromosome's row by one
        placeinrow[rows[i]] += 1

        # Create an axis with a line plot
        ax = Axis(f[rows[i], 1][1, placeinrow[rows[i]]], 
        title=contig_names[i], 
        width=contig_lengths[i]*width_constant, 
        xticks=0:xtickstep:contig_lengths[i], 
        yticks=-1:1:1, 
        limits=(0, contig_lengths[i], 0, 1))

        # Create an axis with a density plot
        bo = Axis(f[rows[i], 1][2, placeinrow[rows[i]]],
        title=contig_names[i], 
        width=contig_lengths[i]*width_constant, 
        xticks=0:xtickstep:contig_lengths[i], 
        yticks=0:0.01:0.03, 
        limits=(0, contig_lengths[i], 0, 0.03))

        CairoMakie.lines!(ax, 1:contig_lengths[i], data1[i], color = (:red, 0.3))

        CairoMakie.density!(bo, data2[i], color=(:blue, 0.3))
        #CairoMakie.scatter!(bo, data2[i], fill(0.01, length(data2[i])), color=(:green, 0.3), marker=:vline)
        CairoMakie.vlines!(bo, data2[i]; ymin = 0, ymax = 0.1, color=(:green, 0.3))

    end 

    resize_to_layout!(f)

    return f

end

# test

plot_chromosome_data(sorted_contig_names[1:3], sorted_contig_lengths[1:3], bins[1:3], data[1:3], data2[1:3];
    width_constant=0.0000001, xtickstep=1000000)

test_names = ["chr1", "chr2", "chr3"]
test_lengths = [100000, 50000, 40000]
test_rows = [1, 2, 2]
test_data = rand.(test_lengths)
test_data2 = []
for length in test_lengths
    push!(test_data2, rand(5000).*length)
end

plot_chromosome_data(
    test_names,
    test_lengths,
    test_rows,
    test_data,
    test_data2,
    width_constant=.01,
    xtickstep=100000)