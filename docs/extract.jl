# Cut the Hα region of the WZ Sge spectra out of the files of the ESO Science Archive
# into docs/data/wzsge. Every header card is kept (ESO's condition for redistribution)
# except those that give the size of the arrays and the checksums. Run with
#
#   julia --project=docs docs/extract.jl [folder of the ESO files]
#
# Without a folder the files are downloaded from the archive, about 43 MB.

using FITSFiles, Logging

const ARCHIVE = "https://dataportal.eso.org/dataPortal/file/"
const NUMBERS = [165, 182, 195, 212, 225, 242, 259, 272, 285, 302, 319, 332, 349, 362,
                 379, 396, 409, 422, 439, 452, 469, 482, 499, 516, 529, 542, 559, 576,
                 589, 606, 619, 636, 653]
const IDS = ["ADP.2025-06-15T13:13:44.$number" for number in NUMBERS]
const WINDOW = (649.0, 664.0)       # nm
const TARGET = joinpath(@__DIR__, "data", "wzsge")
const HISTORY = ["DopplerTomography.jl: arrays cut to 649-664 nm from the ESO file",
                 "NAXIS1, TFORMn, NELEM and the checksums updated to match; gzipped"]

# The same card with another value.
revise(card, value) = Card(card.key, value, card.comment)

function trim(hdus)
    wave = vec(hdus[2].data.WAVE)
    range = findfirst(>=(WINDOW[1]), wave):findlast(<=(WINDOW[2]), wave)
    data = map(column -> column[:, range], hdus[2].data)
    cards = map(hdus[2].cards) do card
        card.key == "NAXIS1" && return revise(card, sum(sizeof, values(data)))
        card.key == "NELEM" && return revise(card, length(range))
        startswith(card.key, "TFORM") && return revise(card, "$(length(range))$(last(card.value))")
        return card
    end
    primary = hdus[1]
    append!(primary.cards, [Card("HISTORY", line) for line in HISTORY])
    # Built from its parts, which keeps the order of the cards.
    return [primary, HDU{Bintable}(cards, data)]
end

function extract(folder)
    mkpath(TARGET)
    for id in IDS
        source = isempty(folder) ? ARCHIVE * id : joinpath(folder, id * ".fits")
        # Windows does not allow a colon in a file name.
        path = joinpath(TARGET, replace(id, ':' => '-') * ".fits")
        # ESO's headers depart from the standard, which `check = false` lets through.
        with_logger(ConsoleLogger(stderr, Logging.Error)) do
            write(path, trim(fits(source)); checksum = true, check = false)
        end
        run(`gzip -9 -n -f $path`)
    end
end

extract(get(ARGS, 1, ""))
