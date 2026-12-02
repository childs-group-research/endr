# Git reports untracked paths with "?? ". Tracked and staged changes always fail.
function check_reference_worktree(checkout)
    status = read(`git -C $checkout status --porcelain=v1 -z --untracked-files=all --ignore-submodules=none`, String)
    for entry in split(status, '\0'; keepempty = false)
        if startswith(entry, "?? ") && basename(entry[4:end]) == ".DS_Store"
            continue
        end
        error("Use a clean upstream checkout. Git reports $(repr(entry)).")
    end
end
