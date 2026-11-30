for src in /mnt/49f170a6-c9bd-4bab-8e52-05b43b248577/SpaceLab_data/jobs/BAPAWELD_*/M_{3,5,10,15,100}/N_300/T_1000/; do
    [[ -d "$src" ]] || continue

    dest="${src/BAPAWELD_/REBAPAWELD_}"

    mkdir -p "$dest"
    rsync -avP "$src" "$dest"
done

# for src in /mnt/49f170a6-c9bd-4bab-8e52-05b43b248577/SpaceLab_data/jobs/BAPAWELD_*/M_{3,5,10,15,100}/N_300/T_1000/; do
#     [[ -d "$src" ]] || continue

#     dest="${src/BAPAWELD_/REBAPAWELD_}"

#     echo "$src -> $dest"
#     rsync -avnP "$src" "$dest"
# done