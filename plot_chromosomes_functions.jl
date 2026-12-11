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

# Function to average line plot values over windows when there is one value
# per base. Windows are non-overlapping and the function accepts a single
# vector for one contig. (For multiple contigs, broadcast this function.) 
function windowed_values(data; winsize = 100000)

    uplim = length(data)
    win_starts = 1:winsize:uplim

    win_data = []

    for start in win_starts

        # Get the theoretical final base of this window 
        win_may_end = start+(winsize-1)

        # Check if win_end is less than the total length and adjust the end of
        # this window accordingly
        if win_may_end <= uplim
            win_real_end = win_may_end
        elseif win_may_end > uplim
            win_real_end = uplim
        end

        # sum values in this window and divide by length, then push
        this_win_sum = sum(data[start:win_real_end])
        this_win_length = length(data[start:win_real_end])
        push!(win_data, (this_win_sum / this_win_length))

    end

    return win_data

end

# Test windowed_values
windowed_values(data[1])

#= This is a quick and dirty(?) way to window the density data, where each
    feature is simply moved to the bin of bases containing the base
    where it occurs. It operates on a single vector of density data, 
    where each entry in the vector is the bp position of a feature of interest 
    in the genome. This way of handling the data doesn't get rid of any events
    or turn them into average coverages per base, it just means that the prior 
    file had entries at 2, 4, and 7 base pairs, and the window size were 10, 
    the result of this function will be all three entries being changed to 1,
    indicating the first window.
=#
function windowed_density(density_data; winsize = 100000)
    # Divide the data by the window size
    div_data = density_data ./ winsize
    # Round the data to the nearest integer, including 0.
    return (round.(Ref(Int), div_data))
end

# Test windowed density

windowed_density(data2[1])

#= Function to get new length from the contig length for plotting windowed data
    It must return at least 1, because even chromosomes with length less than 
    half the window size will still have 1 bin for their data. =#
function windowed_length(length; winsize = 100000)

    new_length = ceil(Int, (length / winsize))

end

using CairoMakie

#= Make a plot that contains stacked axes for each chromosome, with the bottom
    axis containing density data and the top axis containing line plot data
    with one entry per base. 
=# 

function plot_chromosome_data(contig_names, contig_lengths, rows, data1, data2;
                                width_constant=5,
                                xtickstep=20)

    f = Figure(size = (1000,3000))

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

        CairoMakie.vlines!(bo, data2[i]; color=(:gray, 0.05))
        CairoMakie.density!(bo, data2[i], color=(:blue))

    end 

    resize_to_layout!(f)

    return f

end

function plot_windowed_chromosome_data(contig_names, contig_lengths, rows, data1, data2;
                                        # 100 kb windows are the default
                                        winsize=100000,
                                        width_constant=1,
                                        xtickstep=20)

    win_contig_lengths = windowed_length.(contig_lengths; winsize=winsize)

    win_data = windowed_values.(data1; winsize=winsize)

    win_data2 = windowed_density.(data2; winsize=winsize)

    plot_chromosome_data(contig_names, win_contig_lengths, rows, win_data, win_data2;
                    width_constant=width_constant,
                    xtickstep=xtickstep)

end

# test

plot_windowed_chromosome_data(sorted_contig_names[1:20], sorted_contig_lengths[1:20], bins[1:20], data[1:20], data2[1:20];
    width_constant=.8, xtickstep=100)


using GenomicFeatures
using XAM

#= This function takes a chromosome, range, BAM path, and BAM index path as
    input. It outputs a vector with the names of the query sequences for the
    alignments along with a vector of the leftmost position of the alignments
    relative to the reference. This can be used as input to the density
    windowing function. =#

function queries_and_ranges_from_BAM(chr::AbstractString,
                        range::UnitRange,
                        BAM_path::AbstractString;
                        index_path::AbstractString = "$(BAM_path).bai")

    # Make a vector to collect query names
    q_names::Vector{AbstractString} = []

    # Make a vector to collect positions for the alignments
    pos::Vector{Int64} = []

    # Open BAM reader
    reader = open(BAM.Reader, BAM_path, index=index_path)

    # Add records on this chromosome for the chosen query name to the vector
    for record in eachoverlap(reader, chr, range)
        push!(q_names, BAM.tempname(record))
        push!(pos, BAM.position(record))
    end
    close(reader)

    return q_names, pos

end

# Test queries and ranges from chr

testname, testpos = queries_and_ranges_from_BAM("gw2", 1:150000, "combined_vs_ref.bam")

#= This function gets density data from multiple chromosomes. (Why didn't I
    just broadcast? Maybe it's related to also iterating over the lengths.) =# 

function density_from_BAM(names, 
                        lengths, 
                        BAM; 
                        index_path="$(BAM).bai")

    densities = []

    for (i, name) in enumerate(names)

        push!(densities, queries_and_ranges_from_BAM(name, 1:lengths[i], BAM; index_path=index_path)[2])

    end

    return densities

end

# Test

sorted_densities = density_from_BAM(sorted_contig_names, sorted_contig_lengths, "combined_vs_ref.bam")

plot_windowed_chromosome_data(sorted_contig_names[1:20], sorted_contig_lengths[1:20], bins[1:20], data[1:20], sorted_densities[1:20];
    width_constant=.8, xtickstep=100)

# Load data from Darren 
using JLD2
using DataFrames

#= This is a file Darren emailed me which has two structs in it: One is a
    dataframe containing information about the SNP windows he used to
    calculate ViSHet, and the second is a vector of the ViSHet values, one
    for each window. Notably, all the chromosomes are labeled in the dataframe
    so I will need to separate their data into separate vectors to fit it into
    the format my script is currently using. =#
@load "windowed_ViSHet_all.jld2"

#= Turn columns from the dataframe along with from Darren into a vector with
    an entry for each base in the chromsome. All the bases within a given
    window described in the dataframe are given the average ViSHet calculated
    for that window. This is a bit backwards since I am taking average data 
    and applying it back to the things it was averaged over, but I did it 
    because I had already written my own windowing script that expects a value
    per base before subsampling. It was easier to do this than to restructure
    the other functions to accept a different type of input, especially since
    this input from Darren is more of a one-time thing and not a pipeline. =#

function data_from_Darren(# Name of desired chromosome
                        name, 
                        # Length of desired chromosome
                        length, 
                        # Vector of chromosomes that go with each window
                        chrs, 
                        # Vector of first positions for each window
                        first_pos, 
                        # Vector of last positions for each window
                        last_pos, 
                        # Vector of ViSHet (or other) values
                        values)
    inds = findall(chrs.==name)
    firsts = first_pos[inds]
    lasts = last_pos[inds]

    # Create silly vector where everything in the window has the avg value
    silly = fill(0.0, length)
    for (i, first) in enumerate(firsts)
        silly[first:lasts[i]] .= values[inds[i]]
    end

    return silly
end

# Test

test3 = data_from_Darren("gw1", 121941280, windowed_pos_all.chrom, 
                            windowed_pos_all.first_position, 
                            windowed_pos_all.last_position,
                            windowed_ViSHet_all)

#= Apply the data_from_Darren function to get data from each chromosome as its
    own separate vector. =#

function collate_darren_data(names, lengths, chrs, first_pos, last_pos, values)

    data = []
    available = Set(chrs)

    for (i, name) in enumerate(names)

        if !(name in available)
        @warn "Skipping \"$name\": no windows found"
            continue
        end
        this_chr_data = data_from_Darren(name, lengths[i], chrs, first_pos, last_pos, values)
        push!(data, this_chr_data)
    end

    return data

end

vals_from_darren = collate_darren_data(sorted_contig_names, sorted_contig_lengths, windowed_pos_all.chrom, 
                            windowed_pos_all.first_position, 
                            windowed_pos_all.last_position,
                            windowed_ViSHet_all)

# Actually plot all the data together!

plot_windowed_chromosome_data(sorted_contig_names[1:19], sorted_contig_lengths[1:19], bins[1:19], vals_from_darren[1:19], sorted_densities[1:19];
    width_constant=.8, xtickstep=100)