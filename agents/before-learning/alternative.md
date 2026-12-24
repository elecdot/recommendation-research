# When does a replay belong to the playlist?

Independent lead · 2026-12-25 · Worth a prevalence check

[Spotify's exclusion instructions](https://support.spotify.com/ph-en/article/exclude-playlists-or-tracks-from-your-taste-profile/) give a concrete example. A listener can exclude a nightly sleep playlist from their taste profile while plays of the same track outside the playlist still count. [Spotify's discovery interviews, hypothesis 1](https://research.atspotify.com/2018/7/understanding-and-evaluating-user-satisfaction-with-music-discovery) also distinguish background listening from returning to a discovery outside its original playlist. Those goals can both be legitimate. The product team must choose which to serve.

**Can the strongest evidence that a listener will replay a track also be evidence against using it to recommend other tracks?** A listener who plays an album every night may be exceptionally predictable. If every track becomes a separate vote for what else to suggest, one recurring sequence could dominate their profile. That consequence is a conjecture. A favorite album could equally provide excellent clues to further discoveries.

## What could settle it

Compare two histories, `ABC / ABC` and `ABC / CBA`, where each letter is a different song and the slash separates sessions. B occurs twice, in the same positions with the same companions. Its counts, times and session memberships can be identical. Its ordered surroundings recur in only one history. Even storing every session as a set erases the distinction. The missing information might be useful *before* the next session starts, when there is no current queue to continue.

[Tran et al., RecSys 2024, §§2.1, 3.3.2 and 4.2](https://arxiv.org/pdf/2408.16578) offer a strong competing explanation. PISA treats songs within a session as unordered, emphasizes frequent and recent tracks to reduce noise in the long-term profile, and evaluates familiar and new songs separately. PISA variants lead on ten of twelve ranking metrics across Last.fm and Deezer in [§4.5, Table 1](https://arxiv.org/pdf/2408.16578#page=8). The aggregate results leave open how much of that advantage comes from songs played in fixed sequences.

[Vall et al., Fig. 2](https://arxiv.org/pdf/1807.04690#page=3) found comparable next-song ranks after shuffling curated playlists in training or testing. That weakens the case for preserving order by default. Their experiment asks about continuing a playlist, leaving open whether repeated order tells us how much to learn from its songs.

## Cheapest test and reasons to stop

Start with [Celma's Last.fm-1K release, data format and files](https://zenodo.org/records/6090214), a 672.7 MB noncommercial archive with timestamped plays for 992 listeners. This proposal relies on the published schema. The records cannot identify autoplay, actual playlists, satisfaction or intent.

1. Before fitting anything, count how much of each listener's recent profile comes from identical ordered triples recurring across sessions. Exclude ambiguous timestamp ties. Compare against shuffling within each historical session, preserving its tracks, and check sensitivity to the inactivity gap. Stop if excess recurrence is negligible or concentrated in a handful of accounts.
2. Freeze the companions A and C at B's first eligible appearance. Among histories with repeated co-presence, match on frequency, recency, session length, artist overlap and track popularity. At a later chronological cutoff, test whether identical order predicts more future sessions containing B but fewer containing B without either original companion. Keep the denominator fixed across outcomes. Absent companions only establish a change in observed company. A shuffled playlist can produce the same observation.
3. For the discovery decision, hold a collaborative item similarity matrix fixed using other listeners' pre-cutoff records. On earlier windows, fit a multiplier for plays inside recurring triples separately for replay and discovery. Allow both increases and decreases. Compare with binary, frequency, recency and unordered co-presence weights, plus an equally sized random downweighting. Test top-ten recall of songs new to the listener's observed history in later sessions, using identical candidates and paired uncertainty by listener. Keep the replay evaluation separate. If one shared multiplier works equally well, drop the case for two profiles. If unordered repetition suffices, discard the order feature.

The search covered repeat-aware music recommendation, playlist order and [choice within ordered bundles](https://arxiv.org/pdf/2410.21670#page=1). The [2026 PISA extension](https://doi.org/10.1145/3776749) adds artist-level modeling according to the [authors' abstract](https://guillaumesalhagalvan.com/publications/). Its full comparisons and work on repeated sequence mining outside music still need checking before claiming novelty.
