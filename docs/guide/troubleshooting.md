# Troubleshooting

**`start.sh` says Docker is not running**: open Docker Desktop and wait until
it is running (on Linux: `sudo systemctl start docker`), then try again.

**The browser did not open**: copy the address `start.sh` printed, including
the token.

**`docker: permission denied`**: add yourself to the `docker` group
(`sudo usermod -aG docker $USER`, then log out and in), or use `sudo`.

**I changed a notebook and want the original back**:
`git checkout -- <path to the notebook>`.

**A number in the text does not match my output**: a seed or a parameter was
changed; the text matches the committed seeds.

**A test fails after an edit**: read `/tmp/<module>.log`.
