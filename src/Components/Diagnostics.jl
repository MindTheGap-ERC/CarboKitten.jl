# ~/~ begin <<docs/src/debugging.md#src/Components/Diagnostics.jl>>[init]
@component module Diagnostics

import ...CarboKitten: get_logger, default_logger
using ..Common
using Logging
using LoggingExtras: TeeLogger, MinLevelLogger, FileLogger

@kwdef struct Input <: InputPart
    diagnostics::Bool = false
    log_file::String = "./carbokitten.log"
end

function get_logger(input::AbstractInput)
    if input.diagnostics
        io = open(input.log_file, "w+")
        file_logger = MinLevelLogger(FileLogger(input.log_file), Logging.Debug)
        terminal_logger = default_logger()
        return TeeLogger(file_logger, terminal_logger)
    else
        return default_logger()
    end
end

end
# ~/~ end
