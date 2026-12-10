# Contributing to MODFLOW 6

Contributions to MODFLOW 6 are welcome. We ask that contributors follow some guidelines.

<!-- START doctoc generated TOC please keep comment here to allow auto update -->
<!-- DON'T EDIT THIS SECTION, INSTEAD RE-RUN doctoc TO UPDATE -->

- [Conduct](#conduct)
- [Design principles](#design-principles)
- [Submissions](#submissions)
  - [Bugs](#bugs)
  - [Questions](#questions)
  - [Requests](#requests)
  - [Pull requests](#pull-requests)
  - [AI and large language model use](#ai-and-large-language-model-use)
- [Source code](#source-code)
  - [Format](#format)
  - [Style guide](#style-guide)
- [Commit messages](#commit-messages)
  - [Template](#template)
  - [Components](#components)
    - [Type](#type)
    - [Scope](#scope)
    - [Subject](#subject)
    - [Body](#body)
    - [Footer](#footer)

<!-- END doctoc generated TOC please keep comment here to allow auto update -->

## Conduct

Help us keep MODFLOW 6 open and inclusive. Please read and follow our [Code of Conduct](./CODE_OF_CONDUCT.md).

## Design principles

The rest of MODFLOW 6 is built on the choices listed below, and contributions are expected to work within them. A proposal that would change one of them, such as a new cell shape or a different numerical method, is a change to the foundation of the program rather than an addition to it. Discuss such a proposal in an issue or on the [discussions page](https://github.com/MODFLOW-ORG/modflow6/discussions), and reach agreement with the MODFLOW team before starting work; a complete implementation may still not be accepted if the change does not fit the design.

- **Control-volume finite-difference formulation.** The model domain is divided into cells, and each model solves one balance equation for each cell, for one unknown in the cell: head for GWF, concentration for GWT, and temperature for GWE. Flow between two connected cells is calculated from the difference in head between them and a conductance calculated from the properties of the two cells and the geometry of their connection. The calculation is accurate when the line between the two cell centers is perpendicular to the shared face and passes through its midpoint. The XT3D option of the NPF Package corrects for anisotropy and for grids that do not meet this requirement.
- **Prismatic cells.** Every cell of a GWF, GWT, or GWE model has a horizontal top and bottom and vertical sides, and its shape in plan view can be any polygon. The DIS, DISV, and DISU Packages differ in how cells and connections are specified, not in the shape of a cell: DISU does not use layers, but each cell still has a top, a bottom, and an area. A connection is horizontal, across a vertical side, or vertical, across a top or bottom. Saturated thickness, the water table, storage, and many packages, including LAK, MAW, SFR, UZF, and CSUB, depend on the top and bottom elevations of a cell. Cells that are not prisms, such as general polyhedra or cells with a sloping top, are outside the current design.
- **Implicit solution in time.** MODFLOW 6 generally uses implicit methods, so that the length of a time step is set by accuracy and by the timing of stresses rather than by a stability limit. The GWF, GWT, and GWE models solve each time step implicitly. Models and exchanges in the same numerical solution are solved together as one system of equations, and solutions are solved one after another in each time step; for example, a GWF model is solved before the GWT model that uses its flows. Nonlinear terms, such as unconfined flow and the advanced packages, are resolved by outer iterations, and GWF has an optional Newton-Raphson formulation. PRT is an exception: it tracks particles explicitly, using the flows calculated by a GWF model. A term within an implicit solution, such as advection in a transport model, may be treated explicitly or with a different time weighting when the option is opt-in, the rest of the equation remains implicit, and any time step restriction it brings is enforced or reported, for example through ATS.
- **Closed budget.** Every flow of water, solute mass, or energy that a package adds to or removes from a cell is reported in the model budget so that the inflows and outflows for the model balance to within the solver tolerance. A new package or process reports its flows the same way.
- **Features work with the rest of the program.** A new feature should fit into the models it affects, such as GWF, GWT, and GWE, and into their packages and options, without significant changes to them. A feature that works only after extensive changes across the program, or that adds a significant maintenance effort, is unlikely to be accepted. A feature that does not support some packages, options, or models can be accepted when it is opt-in, leaves other simulations unchanged, stops with a clear error at input when it is combined with something it does not support, and its limitations are documented and agreed with the MODFLOW team.
- **Backward compatible.** Existing models keep running. Input is read from block-structured files described by the [definition files](https://modflow6.readthedocs.io/en/stable/_dev/dfn.html) in `doc/mf6io/mf6ivar/dfn`. Changes to input follow the [deprecation policy](./DEVELOPER.md#deprecation-policy).

## Submissions

### Bugs

If you find a bug, you can help us by submitting an issue. Once a maintainer has accepted the issue, you can also submit a pull request with a fix (see [pull requests](#pull-requests)).

Before submitting an issue, please search the issue tracker. Your issue may already have been reported, and the discussion might inform you of workarounds readily available.

We want to fix all issues as soon as possible, but we first need to reproduce and confirm them. We ask that all bug reports provide a minimal, complete, and verifiable example of the problem, including the following information:

- Operating system
- Version of MODFLOW 6
- A description of the problem contrasting actual with expected behavior
- A minimal recipe to reproduce the problem &mdash; e.g. Python/FloPy script or MF6 input files.

Please provide such an example. This saves maintainers time and ultimately allows us to fix more bugs. While we understand it might be difficult to isolate the essence of a problem, bugs can only be investigated or fixed if problems are accurately identified. Issues lacking sufficient information to reproduce may be closed.

File an issue by filling out our [issue form](https://github.com/MODFLOW-ORG/modflow6/issues/new).

### Questions

Please do not open issues for general support questions as we want to keep GitHub issues for bug reports and feature requests. Questions can be asked on the [discussions page](https://github.com/MODFLOW-ORG/modflow6/discussions) under the Q&A category or on [Stack Overflow](https://stackoverflow.com/questions/tagged/modflow6) with tag `modflow6`.

We will systematically close all issues that are requests for general support.

### Requests

You can request a new feature by submitting an issue to our GitHub Repository.

If you would like to implement a new feature:

- **Major** features should be discussed first. A feature that would change one of the [design principles](#design-principles) is always major. Please open an issue and outline your proposal. This will also allow us to coordinate our efforts, prevent duplication of work, and help you craft the change so that it can be accepted into the project.
- **Small** features also start with an issue if you do not have write access to the repository (see [pull requests](#pull-requests)).

To submit a pull request (PR):

1. To avoid duplicating effort, [search](https://github.com/MODFLOW-ORG/modflow6/pulls) for an open or closed PR that relates to your submission. If you do not have write access to the repository, find or open the issue the PR will address and wait for a maintainer to assign it a milestone.
2. Fork the MODFLOW-ORG/modflow6 repo and make your changes in a new branch, following our style and commit message guidelines and [including appropriate test cases](./DEVELOPER.md#writing-tests).
3. For user-facing changes (new features, bug fixes, behavior changes), add a release note file to `doc/ReleaseNotes/items/`. Name the file descriptively, e.g. `wel-auto-flow-reduce-auxname.toml`. The file should be TOML with three attributes:
   ```toml
   section = "features"       # or "fixes", "examples", "documentation"
   subsection = "stress"      # see [subsections] in doc/ReleaseNotes/schema.toml for valid values
   description = "Description of the change..."
   ```
   Items are rendered in `schema.toml` section/subsection order, then by file name.
4. [Check the spelling and formatting](./DEVELOPER.md#formatting) of any modified or new Fortran source files, python files definition files, markdown, and LaTeX files.
5. [Rebuild makefiles](./DEVELOPER.md#generating-makefiles) and update MSVS project files if you added, removed, or renamed any source files.
6. [Run the full test suite](./DEVELOPER.md#running-tests) and make sure all tests pass.
7. Push your branch to GitHub and create a pull request to the `develop` branch, filling in the [pull request template](./.github/PULL_REQUEST_TEMPLATE.md) and linking the issue it addresses.
8. If we suggest changes:
  a. make the required updates
  b. make sure tests still pass
  c. rebase your branch if needed
  d. (force) push to update your PR

That's it! Thank you for your contribution!

If you have installed the pixi environment you can complete steps 3 and 4 using:

```shell
pixi run prepare-pull-request
```

### Pull requests

Pull requests are checked automatically when they are opened or edited.

- **Follow the [pull request template](./.github/PULL_REQUEST_TEMPLATE.md).** Replace the placeholder paragraph with a description of the change, check the items you completed, and delete the rest. The "Removed checklist items not relevant to this pull request" item stays and is checked. A description that does not follow the template fails the check and a comment lists what to fix; the check runs again when the description is edited. A chore, a pull request titled `chore: ...` or `chore(scope): ...`, does not need the template.
- **Address an accepted issue.** Contributors without write access to the repository must open an issue before a pull request, and wait for a maintainer to accept it by assigning it a milestone. The pull request names the issue on the "Closed issue #xxxx" or "Referenced issue or pull request #xxxx" line of the template, or with a closing keyword such as "Closes #1234". A pull request without a linked issue that has a milestone fails the check and a comment says what is missing; the check runs again when the description is edited.
- **Support performance claims with timings.** A pull request that claims a change is faster must report run times before and after the change for a model in the pull request or the test suite.

### AI and large language model use

AI and large language model (LLM) tools may be used to prepare issues and pull requests if:

- for contributors without write access to the repository, the issue or pull request description says that AI was used and names the tool;
- you have reviewed all generated code, documentation, and tests before asking anyone to review them &mdash; you are responsible for the contribution however it was written; and
- issues, pull request descriptions, and comments are written by you, using the terminology already established in the code and documentation; AI-generated text is included only as a quotation clearly attributed to the tool.

Reviewing takes maintainer time. We may close pull requests from contributors new to the project that show little effort to learn the codebase and its conventions, even if they address an accepted issue. A pull request is more likely to be accepted if its author has a background in the area it changes, or shows real effort and a plausible interest in joining the developer community.

Commits on a pull request branch may credit an AI tool with a `Co-Authored-By` trailer, so reviewers can see which commits were generated. Pull requests are squash merged, and the trailer may be removed from the merged commit.

## Source code

### Format

MODFLOW 6 source code is formatted automatically with the [fprettify formatter](https://github.com/pseewald/fprettify). Format rules are specified in the [fprettify configuration file](.fprettify.yaml). See the [developer docs](./DEVELOPER.md#formatting) for instructions on using `fprettify`.

### Style guide

Automated tools like `fprettify` cannot directly address all style concerns. Please review our [style guide](https://modflow6.readthedocs.io/en/latest/_dev/styleguide.html) before submitting your code.

## Commit messages

Adherence to commit message formatting rules results in consistent messages and a more readable project history.

Each commit message consists of three components: **header** (required), **body** (optional) and **footer** (optional). The header has three subcomponents: **type** (required), **scope** (optional) and **subject** (required):

See [the develop branch history](https://github.com/MODFLOW-ORG/modflow6/commits/develop) to get a sense for the commit style.

### Template

The general structure of a commit message is:

```text
<type>(<scope>): <subject>
<BLANK LINE>
<body>
<BLANK LINE>
<footer>
```

### Components

#### Type

Must be one of the following:

- **chore**: Maintenance that does not change the program, its tests, or its documentation, such as dependency or lock file updates
- **ci**: CI configuration files or scripts
- **docs**: Online or PDF documentation
- **feat**: New features
- **fix**: Bug fixes
- **perf**: Performance improvements
- **refactor**: Neither fixes a bug nor adds a feature, but may e.g. improve maintainability
- **style**: Non-functional format/style changes only
- **test**: New tests, corrections to existing tests, test refactors
- **revert**: Revert a previous commit &mdash; the commit message should identify the hash of the commit being reverted

#### Scope

The scope should identify the main target of the change. This might be, for instance:

- a filename
- an MF6 package name
- a Fortran module name
- a section of the documentation, e.g. "releasenotes" or "readme"

#### Subject

The subject contains a succinct description of the change.

Use the imperative, present tense: "change" not "changed" nor "changes". Avoid initial capitalization and do not end the line with a full stop.

#### Body

The body should include the motivation for the change and contrast previous and modified behavior.

Use standard capitalization and punctuation and break long explanations into suitable paragraphs. Single-backtick `code snippets` may be used.

Just as in the **subject**, use the imperative present tense: "change" not "changed" nor "changes".

#### Footer

If the commit closes an issue, the footer should contain a [closing reference](https://help.github.com/articles/closing-issues-via-commit-messages/).

If the commit includes breaking changes, the footer should note this prominently.
