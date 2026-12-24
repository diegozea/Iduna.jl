# Command Execution
# -----------------

# Resolve shared dependencies before starting sample workers.
function _thoraxe_batch()
    env = ThorAxe.command_env()
    aligner = ThorAxe.aligner_executable()
    return (args...; kwargs...) -> ThorAxe.thoraxe(args...; env, aligner, kwargs...)
end

# Follow the log until the direct child exits. A descendant can keep stdout open.
function _forward_stdout(process, path)
    open(path) do io
        while true
            done = process_exited(process)
            write(stderr, io)
            flush(stderr)
            done && return
            sleep(0.1)
        end
    end
end

function _wait_with_progress(process,
        progress_desc::Union{Nothing, AbstractString};
        progress_output::IO = stderr,
        progress_enabled::Bool = _terminal_progress_enabled(progress_output))
    if progress_desc === nothing || !progress_enabled
        wait(process)
        return nothing
    end

    progress = ProgressMeter.ProgressUnknown(;
        desc = String(progress_desc),
        dt = _TRANSCRIPT_QUERY_SPINNER_INTERVAL_SECONDS,
        spinner = true,
        output = progress_output)
    wait_task = @async wait(process)
    completed = false
    try
        while !istaskdone(wait_task)
            ProgressMeter.next!(progress; force = true)
            timedwait(() -> istaskdone(wait_task),
                _TRANSCRIPT_QUERY_SPINNER_INTERVAL_SECONDS; pollint = 0.1)
        end
        wait(wait_task)
        completed = true
    finally
        if completed && success(process)
            ProgressMeter.finish!(progress)
        else
            ProgressMeter.cancel(progress, "External command stopped")
        end
    end
    return nothing
end

function _run_logged_command(command::Cmd,
        stdout_log::AbstractString,
        stderr_log::AbstractString;
        live_stdout::Bool = false,
        progress_desc::Union{Nothing, AbstractString} = nothing,
        progress_output::IO = stderr,
        progress_enabled::Bool = _terminal_progress_enabled(progress_output))
    mkpath(dirname(stdout_log))
    mkpath(dirname(stderr_log))
    # Write directly to both files so closing a pipe cannot discard unread output.
    job = pipeline(command; stdout = stdout_log, stderr = stderr_log)
    program = basename(first(command.exec))
    process = try
        run(job; wait = false)
    catch err
        # The original spawn error can include the entire child environment.
        err isa Base.IOError || rethrow()
        nothing
    end
    process === nothing && error("Could not start $program. See $stderr_log.")
    if live_stdout && !(progress_desc !== nothing && progress_enabled)
        _forward_stdout(process, stdout_log)
    end
    _wait_with_progress(process, progress_desc; progress_output, progress_enabled)
    success(process) ||
        error("$program exited with code $(process.exitcode). See $stderr_log.")
    return nothing
end

function _thoraxe_runner(stdout_log::AbstractString,
        stderr_log::AbstractString;
        live_stdout::Bool = false,
        progress_desc::Union{Nothing, AbstractString} = nothing)
    # ThorAxe.jl builds the exact CLI command. The runner only controls logging
    # and error messages around that command.
    return command -> _run_logged_command(
        command, stdout_log, stderr_log; live_stdout, progress_desc)
end

function _transcript_query_thoraxe_runner(stdout_log::AbstractString,
        stderr_log::AbstractString)
    return _thoraxe_runner(stdout_log, stderr_log;
        live_stdout = true,
        progress_desc = "Running ThorAxe transcript_query: ")
end

function _retry_wait_seconds(attempt::Integer)
    return min(30.0, 2.0^(attempt - 1))
end

function _biomart_cache_dir()
    return Scratch.@get_scratch!("biomart_datasets")
end
