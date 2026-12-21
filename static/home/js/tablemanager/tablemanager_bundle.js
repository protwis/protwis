/**
 * Base class for buttons that act on the items selected through the table's checkbox column.
 * The button is disabled until at least one row is selected. Subclasses set button_config.text and implement _onClick.
 *
 * Buttons that send selection ids to a GPCRdb workflow set the static ID_FIELD to the checkbox data field holding
 * the id (e.g. pdb_code, see GpcrStructureBrowserSerializer.CHECKBOX_DATA_FIELDS), and read the ids with selectedIds.
 */
class SelectionActionButton {

    // Checkbox data field holding an item's selection id, set by subclasses that use selectedIds
    static ID_FIELD = null;

    button_config
    tableManagerReference
    buttonApi = null

    /**
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     * @param {string} text - The button label.
     */
    constructor(tableManagerReference, text) {
        this.tableManagerReference = tableManagerReference;
        this.button_config = {
            text: text,
            enabled: false,
            action: (e, dt, node, config, cb) => { this._onClick(e, dt, node, config, cb) },
        };
    }

    /**
     * Adds the button to the DataTable button bar and keeps it enabled only while rows are selected.
     * @param {number} index - Position at which the button is inserted into the button bar.
     */
    attach(index) {
        this.buttonApi = this.tableManagerReference.dataTableReference.button().add(index, this.button_config);
        this.tableManagerReference.eventPubSub.subscribe('checkboxStateChanged', () => {
            this.buttonApi.enable(this.selectedItems().length > 0);
        });
    }

    /**
     * @returns {Object[]} Checkbox data of the selected items.
     */
    selectedItems() {
        const activeCheckboxes = this.tableManagerReference.state.activeCheckBoxes;
        return activeCheckboxes ? [...activeCheckboxes.values()].map((checkbox) => checkbox.data) : [];
    }

    /**
     * @returns {string[]} Selection ids (the checkbox data field named by the static ID_FIELD) of the selected items.
     */
    selectedIds() {
        const idField = this.constructor.ID_FIELD;
        if (!idField) {
            throw new Error(`${this.constructor.name} does not set ID_FIELD`);
        }
        return this.selectedItems().map((item) => item[idField]);
    }

    /**
     * Plain text of a row's cell, as its column's data type reads it (link text, formatted names, ...).
     * @param {Object} rowData - Row data keyed by column json_id.
     * @param {string} jsonId - The column's json_id.
     * @returns {string} The text, or an empty string if the cell has no value.
     */
    _cellText(rowData, jsonId) {
        const value = rowData[jsonId];
        if (value === null || value === undefined) {
            return "";
        }
        const type = this.tableManagerReference.columns.find((col) => col.json_id === jsonId)?.type;
        return (type ? type.plainText(value) : String(value)) || "";
    }

    /**
     * Click handler, implemented by subclasses.
     */
    _onClick(e, dt, node, config, cb) {
        throw new Error("_onClick must be implemented by the button class");
    }
}

export { SelectionActionButton };



/**
 * Sends the selected items to the sequence alignment workflow, through a conversion view that turns them into their
 * receptors. Subclasses set ID_FIELD, SUBTYPE (the selection subtype of each item) and CONVERT_URL.
 * Relies on the global ClearSelection and AddToSelection functions (browser_functions.js).
 */
class AlignSequencesButton extends SelectionActionButton {

    static SUBTYPE = null;
    static CONVERT_URL = null;

    constructor(tableManagerReference) {
        super(tableManagerReference, "Align sequences");
    }

    _onClick() {
        const { SUBTYPE, CONVERT_URL } = this.constructor;
        ClearSelection("targets");
        this.selectedIds().forEach((id) => AddToSelection("targets", SUBTYPE, id));
        window.location.href = CONVERT_URL;
    }
}

/**
 * Aligns the receptors of the selected experimental structures (checkbox data: pdb_code).
 */
class AlignStructureSequencesButton extends AlignSequencesButton {
    static ID_FIELD = "pdb_code";
    static SUBTYPE = "structure";
    static CONVERT_URL = "/structure/selection_convert";
}

/**
 * Aligns the receptors of the selected models (checkbox data: selection_id, "<entry name>_<state name>").
 */
class AlignModelSequencesButton extends AlignSequencesButton {
    static ID_FIELD = "selection_id";
    static SUBTYPE = "structure_model";
    static CONVERT_URL = "/structure/selection_convert_model";
}

export { AlignSequencesButton, AlignStructureSequencesButton, AlignModelSequencesButton };


class ClearFiltersDefault {
    
    button_config
    tableManagerReference

    /**
     * Creates the Clear Filters button configuration.
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    constructor(tableManagerReference) {
        this.tableManagerReference = tableManagerReference;
        this.button_config = {
            text: 'Clear Filters',
        }
        
        this.button_config.action = (e, dt, node, config, cb) => { this._actionHandler(e, dt, node, config, cb, this.tableManagerReference) };
    }
    
    /**
     * Initialises the clearingFilters state flag, records the table's initial ordering and adds the Clear Filters button
     * to the DataTable button bar.
     * @param {number} index - Position at which the button is inserted into the button bar.
     */
    attach(index) {
        // Initialize the clearingFilters state --- used to prevent unnecessary redraws when clearing filters
        this.tableManagerReference.state.clearingFilters = false;

        // The buttons are attached right after the DataTable is created, so this is the configured initial ordering.
        // The entries are copied, as DataTables may update its ordering array in place when the user orders the table.
        this.initialOrder = this.tableManagerReference.dataTableReference.order()
            .map((entry) => Array.isArray(entry) ? [...entry] : { ...entry });

        this.tableManagerReference.dataTableReference.button().add(index, this.button_config);
    }

    /**
     * Resets the table to its initial state. Resets the col-filter controls in the filter header row, clears the
     * DataTable column and global searches, restores the initial ordering and returns to the first page, then publishes
     * "filtersCleared" so injected controls can reset. The clearingFilters flag is set for the duration, so the
     * resulting redraws are suppressed, and is always released afterwards.
     * @param {Event} e - The click event from the button.
     * @param {DataTables.Api} dt - The DataTables API instance.
     * @param {HTMLElement} node - The button element.
     * @param {Object} config - The button configuration.
     * @param {Function} cb - The Buttons callback (unused).
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    _actionHandler(e, dt, node, config, cb, tableManagerReference) {
        tableManagerReference.state.clearingFilters = true; // Set a flag to indicate that filters are being cleared

        try {
            // Clear the filter controls created by the data types. Only elements marked with the "col-filter" class are
            // reset, so other controls injected into the filter row (e.g. toggle buttons) keep their labels and values.
            const filterHeaderRow = document.getElementById(tableManagerReference.filterHeaderRowId);
            if (filterHeaderRow) {
                const inputs = filterHeaderRow.querySelectorAll('.col-filter');
                inputs.forEach(input => {
                    if (input.type === 'checkbox' || input.type === 'radio') {
                        // Do nothing to checkboxes to preserve row selection state
                    } else if (input.tagName === 'SELECT' && $(input).data('select2')) {
                        $(input).val(null).trigger('change');
                    } else {
                        input.value = '';
                    }
                });
            }

            // Clear the DataTable search state and restore the initial ordering, then redraw once. Each call is made on the
            // table API: chained after columns(), order() would instead order by the selected columns. The full redraw
            // also returns to the first page.
            const dataTable = tableManagerReference.dataTableReference;
            dataTable.search('');
            // Column searches are cleared one column at a time: since DataTables 3, columns().search() sets a single
            // search across all the selected columns together, and leaves each column's own search (set by the column
            // filters through column().search()) in place.
            dataTable.columns().every(function () {
                this.search('');
            });
            dataTable.order(this.initialOrder);
            dataTable.draw();

            // Let injected controls (e.g. filter header toggle buttons) reset themselves to match the cleared state
            tableManagerReference.eventPubSub.publish("filtersCleared");
        } finally {
            // Always release the flag, even if clearing fails part way, otherwise filters would stop triggering redraws
            tableManagerReference.state.clearingFilters = false;
        }
    }
}

export { ClearFiltersDefault };



class ClearSelectionDefault {

    button_config
    tableManagerReference

    /**
     * Creates the Clear Selection button configuration.
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    constructor(tableManagerReference) {
        this.tableManagerReference = tableManagerReference;
        this.button_config = {
            text: 'Clear Selection',
        }

        this.button_config.action = (e, dt, node, config, cb) => { this._actionHandler(e, dt, node, config, cb, this.tableManagerReference) };
    }

    /**
     * Adds the Clear Selection button to the DataTable button bar.
     * @param {number} index - Position at which the button is inserted into the button bar.
     */
    attach(index) {
        this.tableManagerReference.dataTableReference.button().add(index, this.button_config);
    }

    /**
     * Clears the selection. Empties the activeCheckBoxes state and unchecks the checkboxes in the rendered rows, then
     * publishes a single checkboxStateChanged event
     * ({cleared: true, checked: false, clearedCheckBoxes: [[rowId, cellData], ...]}) so subscribers and the master
     * checkbox stay in step. Rows on other pages are unchecked by synchroniseVisibleCheckState when they are drawn.
     * Does nothing if the table has no checkbox column.
     * @param {Event} e - The click event from the button.
     * @param {DataTables.Api} dt - The DataTables API instance.
     * @param {HTMLElement} node - The button element.
     * @param {Object} config - The button configuration.
     * @param {Function} cb - The Buttons callback (unused).
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    _actionHandler(e, dt, node, config, cb, tableManagerReference) {
        const activeCheckboxes = tableManagerReference.state.activeCheckBoxes;
        if (!activeCheckboxes) {
            return;
        }

        const previouslyActive = [...activeCheckboxes];
        activeCheckboxes.clear();

        // Uncheck the rendered checkboxes before notifying, so subscribers see a consistent table
        Checkbox.synchroniseVisibleCheckState(tableManagerReference);

        // A single event for the whole clear. Subscribers that only read the activeCheckBoxes state need nothing more;
        // the rows that were deselected are provided for those that do.
        tableManagerReference.eventPubSub.publish('checkboxStateChanged', { cleared: true, checked: false, clearedCheckBoxes: previouslyActive });
    }
}

export { ClearSelectionDefault };


// Column visibility control built on the DataTables Buttons colvis extension. The columns offered are the TableManager's
// column definitions, listed under their column_group (the super-header name). Clicking a column toggles it; clicking a
// group heading shows all of the group's columns, or hides them all when they are already all visible.
// Requires the DataTables column visibility extension (column_visibility-*.js) to be loaded.
class ColumnVisibility {

    static BUTTON_TEXT = 'Columns';
    static TOOLTIP = 'Show or hide table columns';
    static GROUP_TOOLTIP = 'Show or hide all columns in this group';
    // Added to the popup by the collectionLayout option; used to find the popup and to scope the column layout to it
    static LAYOUT_CLASS = 'colvis_grouped_columns';
    static GROUP_COLUMN_CLASS = 'colvis_group_column';
    static POPOVER_EVENT = 'buttons-popover.dt.colvisGroups';

    button_config
    tableManagerReference

    /**
     * Creates the column visibility (colvis) button configuration, with one toggle per column grouped under its
     * column_group heading.
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    constructor(tableManagerReference) {
        this.tableManagerReference = tableManagerReference;
        this.button_config = {
            extend: 'colvis',
            text: ColumnVisibility.BUTTON_TEXT,
            titleAttr: ColumnVisibility.TOOLTIP,
            className: 'colvis_button',
            collectionLayout: ColumnVisibility.LAYOUT_CLASS,
            buttons: this._buildCollectionButtons(),
        }
    }

    /**
     * Adds the column visibility button to the DataTable button bar and binds the popover handler that regroups the
     * popup's buttons. The handler is bound on document and shared by all tables, so re-binding replaces the previous one.
     * @param {number} index - Position at which the button is inserted into the button bar.
     */
    attach(index) {
        this.tableManagerReference.dataTableReference.button().add(index, this.button_config);
        // Buttons fires buttons-popover once a collection is drawn; regroup the popup's buttons into one column per group.
        // Bound on document (one handler shared by all tables), so re-binding replaces the previous handler
        $(document).off(ColumnVisibility.POPOVER_EVENT).on(ColumnVisibility.POPOVER_EVENT, ColumnVisibility._arrangeGroupColumns);
    }

    /**
     * Moves the group headings and column toggles into one column per group. Each heading starts a new column;
     * any columns without a group before the first heading go in a column of their own.
     * The popup's buttons are reused on every open, so they are collected from within the menu (which may already hold
     * the column wrappers from the previous open) rather than from its direct children.
     */
    static _arrangeGroupColumns() {
        document.querySelectorAll(`.dt-button-collection.${ColumnVisibility.LAYOUT_CLASS} > [role="menu"]`).forEach((menu) => {
            const columns = [];
            let current = null;
            Array.from(menu.querySelectorAll('.dt-button')).forEach((button) => {
                if (current === null || button.classList.contains('colvis_group_button')) {
                    current = document.createElement('div');
                    current.className = ColumnVisibility.GROUP_COLUMN_CLASS;
                    columns.push(current);
                }
                current.appendChild(button);
            });
            menu.replaceChildren(...columns);
        });
    }

    /**
     * Returns the columns the user can toggle. Checkbox columns are excluded because they have no title, and columns
     * configured as initially hidden are excluded because they are helper columns (e.g. the flags behind the toggle buttons).
     * @returns {Object[]} The TableManager column definitions that can be toggled.
     */
    _toggleableColumns() {
        return this.tableManagerReference.columns.filter((col) => col.data_type !== 'checkbox' && col.visible !== false);
    }

    /**
     * Groups the toggleable columns by column_group, in col_idx order. Columns without a group share a single unnamed group.
     * @returns {Map<?string, Object[]>} Map of group name (null for ungrouped columns) to its column definitions.
     */
    _groupColumns() {
        const groups = new Map();
        this._toggleableColumns().forEach((col) => {
            const name = col.column_group ?? null;
            if (!groups.has(name)) groups.set(name, []);
            groups.get(name).push(col);
        });
        return groups;
    }

    /**
     * Builds the buttons shown in the column visibility popup: a heading button for each named group followed by a
     * toggle button for each of its columns.
     * @returns {Object[]} The DataTables Buttons definitions for the popup.
     */
    _buildCollectionButtons() {
        const buttons = [];

        this._groupColumns().forEach((columns, groupName) => {
            if (groupName !== null) {
                buttons.push(this._groupHeadingButton(groupName, columns));
            }
            columns.forEach((col) => {
                buttons.push({
                    extend: 'columnToggle',
                    columns: col.col_idx,
                    text: String(col.title || col.json_id),
                    className: 'colvis_column_button',
                });
            });
        });

        return buttons;
    }

    /**
     * Creates the heading button for a column group. Clicking it shows all of the group's columns, or hides them all
     * when they are already all visible. The button is shown as active while every column in the group is visible.
     * @param {string} groupName - The column_group name, used as the button text.
     * @param {Object[]} columns - The column definitions in the group.
     * @returns {Object} The DataTables Buttons definition for the heading.
     */
    _groupHeadingButton(groupName, columns) {
        const indexes = columns.map((col) => col.col_idx);
        const allVisible = (dt) => indexes.every((idx) => dt.column(idx).visible());

        return {
            text: groupName,
            titleAttr: ColumnVisibility.GROUP_TOOLTIP,
            className: 'colvis_group_button',
            action: (e, dt) => {
                dt.columns(indexes).visible(!allVisible(dt), false);
                dt.columns.adjust();
            },
            // Shown as active while every column in the group is visible
            init: function (dt) {
                const refresh = () => this.active(allVisible(dt));
                refresh();
                dt.on('column-visibility.dt', refresh);
            },
        };
    }
}

export { ColumnVisibility };



/**
 * Base for buttons that copy one value per selected structure to the clipboard, one per line.
 *
 * Values are read from the checkbox data when it carries the field (instant, no request). Otherwise they are read from
 * the table's row data, as the plain text of the given column, which needs the rows to be fetched (a request on
 * server side tables), so the table does not need the field added to its checkbox data.
 * WARNING: Copying after an await can be refused by some browsers, because the click gesture may have expired,
 * to be completely sure the copy is successful, the desired values should be in the checkbox data, or the table should be client side.
 * Only use the fallback for large values such as long sequences, where the checkbox data would be too large.
 * Relies on the global showAlert function (gpcrdb.js).
 */
class CopySelectedButton extends SelectionActionButton {

    /**
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     * @param {string} text - The button label.
     * @param {string} checkboxField - Checkbox data field to copy.
     * @param {string} columnJsonId - json_id of the column to copy when the checkbox data lacks the field.
     * @param {string} label - Plural name of the copied values, used in alerts.
     */
    constructor(tableManagerReference, text, checkboxField, columnJsonId, label) {
        super(tableManagerReference, text);
        this.checkboxField = checkboxField;
        this.columnJsonId = columnJsonId;
        this.label = label;
    }

    async _onClick() {
        let values;
        try {
            values = await this._selectedValues();
        } catch (error) {
            console.error("Fetching the selected structures failed:", error);
            showAlert("Could not load the selected structures", "danger");
            return;
        }

        values = values.filter((value) => value);
        if (values.length === 0) {
            showAlert(`No ${this.label} available for the selected structures`, "warning");
            return;
        }
        try {
            await navigator.clipboard.writeText(values.join("\n"));
            showAlert(`${this.label} copied to clipboard!`, "success");
        } catch (error) {
            showAlert(`Could not copy ${this.label} to the clipboard`, "danger");
        }
    }

    /**
     * @returns {Promise<string[]>} One value per selected structure, from the checkbox data if every selected
     *   structure's checkbox data has the field, otherwise from the column's cells.
     */
    async _selectedValues() {
        const structures = this.selectedItems();
        if (structures.every((structure) => this.checkboxField in structure)) {
            return structures.map((structure) => structure[this.checkboxField]);
        }

        const table = this.tableManagerReference;
        const rows = await table.dataSource.getRowsById(table.state.activeCheckBoxes.keys());
        return rows.map((rowData) => this._cellText(rowData, this.columnJsonId));
    }
}

class CopyUniprotButton extends CopySelectedButton {
    constructor(tableManagerReference) {
        super(tableManagerReference, "Copy UniProt IDs", "uniprot_entry_name", "uniprot", "UniProt IDs");
    }
}

class CopyPdbButton extends CopySelectedButton {
    constructor(tableManagerReference) {
        super(tableManagerReference, "Copy PDB IDs", "pdb_code", "pdb", "PDB IDs");
    }
}

export { CopyUniprotButton, CopyPdbButton };



/**
 * Downloads the selected items. Subclasses set TEXT (the button label), MAX (the most items per download, or null for
 * no limit) and implement _download.
 * Relies on the global showAlert function (gpcrdb.js).
 */
class DownloadSelectedButton extends SelectionActionButton {

    static TEXT = "Download";
    static MAX = null;

    constructor(tableManagerReference) {
        // new.target.TEXT reads the static TEXT property of whichever child class was actually instantiated with new
        super(tableManagerReference, new.target.TEXT);
    }

    _onClick() {
        const max = this.constructor.MAX;
        const items = this.selectedItems();
        if (max && items.length > max) {
            showAlert(`Maximum number of selected entries is ${max}`, "warning");
            return;
        }
        this._download(items);
    }

    /**
     * Starts the download, implemented by subclasses.
     * @param {Object[]} items - Checkbox data of the selected items.
     */
    _download(items) {
        throw new Error("_download must be implemented by the button class");
    }
}

/**
 * Downloads the PDB files of the selected experimental structures (checkbox data: pdb_code).
 * Relies on the global ClearSelection and AddToSelection functions (browser_functions.js).
 */
class DownloadStructuresButton extends DownloadSelectedButton {

    static ID_FIELD = "pdb_code";
    static TEXT = "Download PDBs";
    static MAX = 100;

    _download() {
        ClearSelection("targets");
        AddToSelection("targets", "structure_many", this.selectedIds().join(","));
        window.location.href = "/structure/pdb_download";
    }
}

/**
 * Downloads the selected models as a zip (checkbox data: model_id, the StructureModel primary key).
 */
class DownloadModelsButton extends DownloadSelectedButton {

    static TEXT = "Download models";

    _download(items) {
        window.location.href = "/structure/hommod_download?ids=" + items.map((item) => item.model_id).join(",");
    }
}

/**
 * Downloads the selected ligand complex models as a zip (checkbox data: structure_id, the Structure primary key).
 */
class DownloadLigandComplexModelsButton extends DownloadSelectedButton {

    static TEXT = "Download models";

    _download(items) {
        window.location.href = "/structure/lig_complexmod_download?ids=" + items.map((item) => item.structure_id).join(",");
    }
}

export { DownloadSelectedButton, DownloadStructuresButton, DownloadModelsButton, DownloadLigandComplexModelsButton };



class ExcelDefault {

    button_config
    tableManagerReference

    /**
     * Creates the Excel export button configuration. The export covers every row matching the current search and
     * filters, across all pages (on server-side tables the rows are fetched from the server), in the table's current
     * order. It keeps the super-header and column title rows and drops the rows below the title row. Each cell exports
     * the value from its column data type's exportValue (by default its plain text).
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    constructor(tableManagerReference) {
        this.tableManagerReference = tableManagerReference;
        const self = this;
        this.button_config = {
            extend: 'excel',
            text: 'Export (Excel)',
            // Buttons calls the action with the button API as this, which the excel action needs
            action: function (e, dt, node, config, cb) {
                self._export(this, e, dt, node, config, cb);
            },
        }
    }

    /**
     * Adds the Excel export button to the DataTable button bar.
     * @param {number} index - Position at which the button is inserted into the button bar.
     */
    attach(index) {
        this.tableManagerReference.dataTableReference.button().add(index, this.button_config);
    }

    /**
     * Gets the rows matching the current search and filters from the data source and runs the Excel export on them.
     * If the rows can't be fetched the error is logged and no file is produced.
     * @param {Object} buttonApi - The Buttons API instance for the clicked button.
     * @param {Event} e - The click event from the button.
     * @param {DataTables.Api} dt - The DataTables API instance.
     * @param {HTMLElement} node - The button element.
     * @param {Object} config - The button configuration.
     * @param {Function} cb - The Buttons callback, called when the export is done.
     * @returns {Promise<void>}
     */
    async _export(buttonApi, e, dt, node, config, cb) {
        let rows;
        try {
            rows = await this.tableManagerReference.dataSource.getExportRows(true);
        } catch (error) {
            console.error('Excel export failed: could not get the rows to export.', error);
            cb();
            return;
        }

        runExcelExport(this.tableManagerReference, rows, buttonApi, e, dt, node, config, cb);
    }
}

export { ExcelDefault };


// Shared Excel export logic for the Excel buttons. The rows to export come from the table's data source rather than from
// DataTables' loaded rows, so server-side tables export every matching row instead of only the current page.

/**
 * Gets the export value of a cell, from its column data type's exportValue.
 * @param {Object} tableManagerReference - The TableManager instance that owns the table.
 * @param {Object} rowData - The full row data.
 * @param {number} colIdx - The DataTables column index.
 * @returns {*} The value to export.
 */
function exportCell(tableManagerReference, rowData, colIdx) {
    const column = tableManagerReference.columns.find((col) => col.col_idx === colIdx);
    if (!column) {
        return '';
    }

    const cellData = $.fn.dataTable.util.get(column.json_id)(rowData);
    return column.type.exportValue(cellData, rowData, tableManagerReference);
}

/**
 * Runs the Buttons excel action on the given rows. The export keeps the super-header and column title rows, drops the
 * rows below the title row, and replaces the body with the given rows.
 * @param {Object} tableManagerReference - The TableManager instance that owns the table.
 * @param {Array<Object>} rows - The row data of each row to export, in export order.
 * @param {Object} buttonApi - The Buttons API instance for the clicked button (the action's this).
 * @param {Event} e - The click event from the button.
 * @param {DataTables.Api} dt - The DataTables API instance.
 * @param {HTMLElement} node - The button element.
 * @param {Object} config - The button configuration.
 * @param {Function} cb - The Buttons callback, called when the export is done.
 */
function runExcelExport(tableManagerReference, rows, buttonApi, e, dt, node, config, cb) {
    // Checkbox columns are for row selection only, so they are left out of the export
    const checkboxIndexes = new Set(
        tableManagerReference.columns.filter((col) => col.data_type === 'checkbox').map((col) => col.col_idx)
    );
    // The columns to export are the non-checkbox columns, in the order they are displayed on screen
    const columnIndexes = dt.columns().indexes().toArray().filter((colIdx) => !checkboxIndexes.has(colIdx));
    const exportConfig = {
        ...config,
        filename: tableManagerReference.dataTablesOptions.exportFileName ?? "gprcdb_table_export",
        title: null,
        exportOptions: {
            ...config.exportOptions,
            columns: columnIndexes,
            // The body is built from the given rows, so Buttons doesn't need to render any of the table's rows
            rows: () => false,
            customizeData: (data) => {
                // Buttons exports every header row DataTables knows about. Keep the super-headers (optional) and column titles,
                // and drop the category count and filter rows below the title row.
                const keepSuperHeaders = tableManagerReference.dataTablesOptions.exportKeepSuperHeaders ?? true;
                const headerOffset = tableManagerReference.hasSuperHeaders() && !keepSuperHeaders ? 1 : 0;
                
                data.headerStructure = data.headerStructure.slice(headerOffset, tableManagerReference.titleRowIndex + 1);                

                // Columns can set exportHeaderOverride to replace their title in the export, for titles that only make
                // sense under a super-header on screen. The title row is the last kept header row.
                const titleRow = data.headerStructure[data.headerStructure.length - 1];
                columnIndexes.forEach((colIdx, exportIdx) => {
                    const column = tableManagerReference.columns.find((col) => col.col_idx === colIdx);
                    const override = column?.exportHeaderOverride;
                    if (override === undefined || override === null) {
                        return;
                    }
                    data.header[exportIdx] = override;
                    if (titleRow[exportIdx]) {
                        titleRow[exportIdx].title = override;
                    }
                });

                data.body = rows.map((rowData) => columnIndexes.map((colIdx) => exportCell(tableManagerReference, rowData, colIdx)));
            }
        }
    };

    $.fn.dataTable.ext.buttons.excelHtml5.action.call(buttonApi, e, dt, node, exportConfig, cb);
}

export { runExcelExport };



/**
 * Excel export button with a dropdown of export modes: every row, the rows matching the current search and filters,
 * or the checked rows. The checked rows mode is only offered if the table has a checkbox column, and is disabled while
 * no rows are checked. Rows come from the table's data source, so server-side tables export every matching row rather
 * than only the loaded page.
 */
class ExcelExtended {

    static MODES = {
        all: 'Export All',
        filtered: 'Export Filtered',
        selected: 'Export Selected',
    };

    button_config
    tableManagerReference

    /**
     * Creates the Excel export collection button configuration, with one excel button per export mode.
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    constructor(tableManagerReference) {
        this.tableManagerReference = tableManagerReference;
        this.checkboxColumn = this.tableManagerReference.columns.find((col) => col.data_type === 'checkbox');

        const modes = this.checkboxColumn ? ['all', 'filtered', 'selected'] : ['all', 'filtered'];
        this.button_config = {
            extend: 'collection',
            text: 'Export (Excel)',
            buttons: modes.map((mode) => this._modeButton(mode)),
        }
    }

    /**
     * Adds the Excel export button to the DataTable button bar.
     * @param {number} index - Position at which the button is inserted into the button bar.
     */
    attach(index) {
        this.tableManagerReference.dataTableReference.button().add(index, this.button_config);
    }

    /**
     * Creates the excel button for an export mode. Its action gets the mode's rows from the data source, then runs the
     * Buttons excel action with those rows as the export body. The selected mode is enabled only while rows are checked.
     * @param {string} mode - The export mode: "all", "filtered" or "selected".
     * @returns {Object} The DataTables Buttons definition for the mode.
     */
    _modeButton(mode) {
        const self = this;
        const button = {
            extend: 'excel',
            text: ExcelExtended.MODES[mode],
            // Buttons calls the action with the button API as this, which the excel action needs
            action: function (e, dt, node, config, cb) {
                self._export(mode, this, e, dt, node, config, cb);
            },
        };

        if (mode === 'selected') {
            button.init = function () {
                const refresh = () => this.enable(self.tableManagerReference.state.activeCheckBoxes.size > 0);
                refresh();
                self.tableManagerReference.eventPubSub.subscribe('checkboxStateChanged', refresh);
            };
        }

        return button;
    }

    /**
     * Gets the rows for an export mode and runs the Buttons excel action on them. The export keeps the super-header and
     * column title rows, drops the rows below the title row, and replaces the body with the mode's rows. Buttons shows
     * the button as processing until cb is called.
     * @param {string} mode - The export mode: "all", "filtered" or "selected".
     * @param {Object} buttonApi - The Buttons API instance for the clicked button.
     * @param {Event} e - The click event from the button.
     * @param {DataTables.Api} dt - The DataTables API instance.
     * @param {HTMLElement} node - The button element.
     * @param {Object} config - The button configuration.
     * @param {Function} cb - The Buttons callback, called when the export is done.
     * @returns {Promise<void>}
     */
    async _export(mode, buttonApi, e, dt, node, config, cb) {
        let rows;
        try {
            rows = await this._exportRows(mode);
        } catch (error) {
            console.error(`Excel export failed: could not get the rows for "${ExcelExtended.MODES[mode]}".`, error);
            cb();
            return;
        }

        runExcelExport(this.tableManagerReference, rows, buttonApi, e, dt, node, config, cb);
    }

    /**
     * Gets the row data to export for a mode, in the table's current order. The selected mode exports every checked row,
     * whether or not it matches the current search and filters.
     * @param {string} mode - The export mode: "all", "filtered" or "selected".
     * @returns {Promise<Array<Object>>} The row data of each row to export.
     */
    async _exportRows(mode) {
        const dataSource = this.tableManagerReference.dataSource;
        if (mode === 'filtered') {
            return dataSource.getExportRows(true);
        }

        const rows = await dataSource.getExportRows(false);
        if (mode === 'all') {
            return rows;
        }

        const activeCheckboxes = this.tableManagerReference.state.activeCheckBoxes;
        return rows.filter((rowData) => {
            const rowId = rowData[this.checkboxColumn.json_id]?.row_id;
            return rowId != null && activeCheckboxes.has(Number.parseInt(rowId));
        });
    }
}

export { ExcelExtended };


class ShowBestResolution {

    // json_id of the boolean-like column flagging the best resolution row for each receptor and state
    static COLUMN_JSON_ID = 'resolution_best';
    static ON_TOOLTIP = 'Limit table to showing only the best resolution (for each receptor and state)';
    static OFF_TOOLTIP = 'Show all resolutions (for each receptor and state)';
    static BUTTON_TEXT_ON = 'Show Best Resolution';
    static BUTTON_TEXT_OFF = 'Show All Resolutions';

    button_config
    tableManagerReference
    buttonNode = null
    bestOnly = false

    /**
     * Creates the Show Best Resolution toggle button configuration, starting in the "On" state (filter off).
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    constructor(tableManagerReference) {
        this.tableManagerReference = tableManagerReference;
        this.button_config = {
            text: ShowBestResolution.BUTTON_TEXT_ON,
            className: 'toggle_on',
            titleAttr: ShowBestResolution.ON_TOOLTIP,
        }

        this.button_config.action = (e, dt, node, config, cb) => { this._actionHandler(node) };
    }

    /**
     * Adds the toggle button to the DataTable button bar and subscribes to "filtersCleared" so the toggle resets
     * when Clear Filters is used.
     * @param {number} index - Position at which the button is inserted into the button bar.
     */
    attach(index) {
        this.tableManagerReference.dataTableReference.button().add(index, this.button_config);

        // Reset the toggle to its initial "On" state (filter off) when Clear Filters clears all column searches
        this.tableManagerReference.eventPubSub.subscribe('filtersCleared', () => {
            this.bestOnly = false;
            this._renderState();
        });
    }

    /**
     * Toggles the best resolution filter on the resolution_best column and updates the button to match.
     * @param {HTMLElement} node - The button element that was clicked.
     */
    _actionHandler(node) {
        this.buttonNode = node;
        this.bestOnly = !this.bestOnly;

        const column = this.tableManagerReference.columns.find((x) => x.json_id == ShowBestResolution.COLUMN_JSON_ID);
        // Filter on: hide rows where the best resolution flag is not "true". Filter off: no terms.
        const terms = this.bestOnly ? [{ value: 'true', contains: false }] : [];
        this.tableManagerReference.dataSource.applyColumnFilter(column, { type: 'text', terms: terms });

        this._renderState();
    }

    /**
     * Updates the button to show the action it offers next. Does nothing until the button has been clicked, while the
     * initial state is still showing.
     */
    _renderState() {
        if (!this.buttonNode) return; // Never clicked, so the initial "On" state is still showing

        const $node = $(this.buttonNode);
        $node.toggleClass('toggle_on', !this.bestOnly);
        $node.toggleClass('toggle_off', this.bestOnly);
        $node.attr('title', this.bestOnly ? ShowBestResolution.OFF_TOOLTIP : ShowBestResolution.ON_TOOLTIP);
        $node.text(this.bestOnly ? ShowBestResolution.BUTTON_TEXT_OFF : ShowBestResolution.BUTTON_TEXT_ON);
    }
}

export { ShowBestResolution };


class ShowClosestToHuman {

    // json_id of the boolean-like column flagging the Human (or closest species) row for each receptor and state
    static COLUMN_JSON_ID = 'closest_to_human';
    static ON_TOOLTIP = 'Limit table to showing only Human or closest species (for each receptor and state)';
    static OFF_TOOLTIP = 'Show all structures';
    static BUTTON_TEXT_ON = 'Show Human (Or Closest) Only';
    static BUTTON_TEXT_OFF = 'Show All Structures';

    button_config
    tableManagerReference
    buttonNode = null
    closestOnly = false

    /**
     * Creates the Show Human (Or Closest) Only toggle button configuration, starting in the initial state (filter off).
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    constructor(tableManagerReference) {
        this.tableManagerReference = tableManagerReference;
        this.button_config = {
            text: ShowClosestToHuman.BUTTON_TEXT_ON,
            className: 'toggle_on',
            titleAttr: ShowClosestToHuman.ON_TOOLTIP,
        }

        this.button_config.action = (e, dt, node, config, cb) => { this._actionHandler(node) };
    }

    /**
     * Adds the toggle button to the DataTable button bar and subscribes to "filtersCleared" so the toggle resets
     * when Clear Filters is used.
     * @param {number} index - Position at which the button is inserted into the button bar.
     */
    attach(index) {
        this.tableManagerReference.dataTableReference.button().add(index, this.button_config);

        // Reset the toggle to its initial state (filter off) when Clear Filters clears all column searches
        this.tableManagerReference.eventPubSub.subscribe('filtersCleared', () => {
            this.closestOnly = false;
            this._renderState();
        });
    }

    /**
     * Toggles the closest to human filter on the closest_to_human column and updates the button to match.
     * @param {HTMLElement} node - The button element that was clicked.
     */
    _actionHandler(node) {
        this.buttonNode = node;
        this.closestOnly = !this.closestOnly;

        const column = this.tableManagerReference.columns.find((x) => x.json_id == ShowClosestToHuman.COLUMN_JSON_ID);
        // Filter on: hide rows where the closest to human flag is not "true". Filter off: no terms.
        const terms = this.closestOnly ? [{ value: 'true', contains: false }] : [];
        this.tableManagerReference.dataSource.applyColumnFilter(column, { type: 'text', terms: terms });

        this._renderState();
    }

    /**
     * Shows the button as the action it offers next. Does nothing until the button has been clicked, while the
     * initial state is still showing.
     */
    _renderState() {
        if (!this.buttonNode) return; // Never clicked, so the initial state is still showing

        const $node = $(this.buttonNode);
        $node.toggleClass('toggle_on', !this.closestOnly);
        $node.toggleClass('toggle_off', this.closestOnly);
        $node.attr('title', this.closestOnly ? ShowClosestToHuman.OFF_TOOLTIP : ShowClosestToHuman.ON_TOOLTIP);
        $node.text(this.closestOnly ? ShowClosestToHuman.BUTTON_TEXT_OFF : ShowClosestToHuman.BUTTON_TEXT_ON);
    }
}

export { ShowClosestToHuman };


class ShowRepresentatives {

    // json_id of the boolean-like column flagging the representative structures
    static COLUMN_JSON_ID = 'representative';
    static ON_TOOLTIP = 'Limit table to showing only the representative structures';
    static OFF_TOOLTIP = 'Show all structures';
    static BUTTON_TEXT_ON = 'Show Representatives Only';
    static BUTTON_TEXT_OFF = 'Show All Structures';

    button_config
    tableManagerReference
    buttonNode = null
    representativesOnly = false

    /**
     * Creates the Show Representatives toggle button configuration, starting in the "On" state (filter off).
     * @param {Object} tableManagerReference - The TableManager instance that owns the table.
     */
    constructor(tableManagerReference) {
        this.tableManagerReference = tableManagerReference;
        this.button_config = {
            text: ShowRepresentatives.BUTTON_TEXT_ON,
            className: 'toggle_on',
            titleAttr: ShowRepresentatives.ON_TOOLTIP,
        }

        this.button_config.action = (e, dt, node, config, cb) => { this._actionHandler(node) };
    }

    /**
     * Adds the toggle button to the DataTable button bar and subscribes to "filtersCleared" so the toggle resets
     * when Clear Filters is used.
     * @param {number} index - Position at which the button is inserted into the button bar.
     */
    attach(index) {
        this.tableManagerReference.dataTableReference.button().add(index, this.button_config);

        // Reset the toggle to its initial "On" state (filter off) when Clear Filters clears all column searches
        this.tableManagerReference.eventPubSub.subscribe('filtersCleared', () => {
            this.representativesOnly = false;
            this._renderState();
        });
    }

    /**
     * Toggles the representative filter on the representative column and updates the button to match.
     * @param {HTMLElement} node - The button element that was clicked.
     */
    _actionHandler(node) {
        this.buttonNode = node;
        this.representativesOnly = !this.representativesOnly;

        const column = this.tableManagerReference.columns.find((x) => x.json_id == ShowRepresentatives.COLUMN_JSON_ID);
        // Filter on: hide rows where the representative flag is not "true". Filter off: no terms.
        const terms = this.representativesOnly ? [{ value: 'true', contains: false }] : [];
        this.tableManagerReference.dataSource.applyColumnFilter(column, { type: 'text', terms: terms });

        this._renderState();
    }

    /**
     * Updates the button to show the action it offers next. Does nothing until the button has been clicked, while the
     * initial state is still showing.
     */
    _renderState() {
        if (!this.buttonNode) return; // Never clicked, so the initial "On" state is still showing

        const $node = $(this.buttonNode);
        $node.toggleClass('toggle_on', !this.representativesOnly);
        $node.toggleClass('toggle_off', this.representativesOnly);
        $node.attr('title', this.representativesOnly ? ShowRepresentatives.OFF_TOOLTIP : ShowRepresentatives.ON_TOOLTIP);
        $node.text(this.representativesOnly ? ShowRepresentatives.BUTTON_TEXT_OFF : ShowRepresentatives.BUTTON_TEXT_ON);
    }
}

export { ShowRepresentatives };



/**
 * Sends the selected items to the superposition workflow.
 *
 * The superposition workflow can return to the table to pick its reference or targets, signalled by the URL hash
 * (#keepselectionreference / #keepselectiontargets); the button then adds the selection to that part of the workflow.
 * Otherwise it opens a modal listing the selected items, where clicking one makes it the reference and the
 * others the targets. The modal is built on each click from MODAL_COLUMNS, headed by the table's column titles;
 * the page only needs to load modal.css for its styling.
 *
 * Subclasses set ID_FIELD, REFERENCE_SUBTYPE and TARGETS_SUBTYPE (the selection subtypes the workflow expects),
 * MODAL_COLUMNS and NOUN (the plural name of the items, used in the modal).
 *
 * Relies on the global ClearSelection, AddToSelection and showAlert functions (browser_functions.js, gpcrdb.js).
 */
class SuperpositionButton extends SelectionActionButton {

    static MAX_SUPERPOSE = 50;
    static WORKFLOW_URL = "/structure/superposition_workflow_index#keepselection";
    static MODAL_ID = "tablemanager-superposition-modal";

    static REFERENCE_SUBTYPE = null;
    static TARGETS_SUBTYPE = null;
    // json ids of the modal's columns, after its checkbox column
    static MODAL_COLUMNS = [];
    static NOUN = "items";

    mode

    constructor(tableManagerReference) {
        const hash = window.location.hash;
        const mode = hash === "#keepselectionreference" ? "reference"
                   : hash === "#keepselectiontargets" ? "targets"
                   : "default";
        const text = mode === "reference" ? "Add reference to superposition"
                   : mode === "targets" ? "Add targets to superposition"
                   : "Superposition";
        super(tableManagerReference, text);
        this.mode = mode;
    }

    _onClick() {
        const ids = this.selectedIds();
        const { REFERENCE_SUBTYPE: referenceSubtype, TARGETS_SUBTYPE: targetsSubtype } = this.constructor;
        if (ids.length > SuperpositionButton.MAX_SUPERPOSE) {
            showAlert(`Maximum number of selected entries is ${SuperpositionButton.MAX_SUPERPOSE}`, "warning");
            return;
        }

        if (this.mode === "reference") {
            if (ids.length !== 1) {
                showAlert("Please select exactly one entry as reference", "danger");
                return;
            }
            AddToSelection("reference", referenceSubtype, ids[0]);
            window.location.href = SuperpositionButton.WORKFLOW_URL;
        } else if (this.mode === "targets") {
            AddToSelection("targets", targetsSubtype, ids.join(","));
            window.location.href = SuperpositionButton.WORKFLOW_URL;
        } else {
            this._openModal();
        }
    }

    /**
     * Lists the selected items; clicking one makes it the reference and the others the targets.
     */
    async _openModal() {
        const {
            ID_FIELD: idField,
            REFERENCE_SUBTYPE: referenceSubtype,
            TARGETS_SUBTYPE: targetsSubtype,
            MODAL_COLUMNS: modalColumns,
        } = this.constructor;
        const table = this.tableManagerReference;
        let rows;
        try {
            rows = await table.dataSource.getRowsById(table.state.activeCheckBoxes.keys());
        } catch (error) {
            console.error(`Fetching the selected ${this.constructor.NOUN} failed:`, error);
            showAlert(`Could not load the selected ${this.constructor.NOUN}`, "danger");
            return;
        }

        ClearSelection("targets");
        ClearSelection("reference");

        const { modal, tbody } = this._buildModal(modalColumns);

        const ids = rows.map((rowData) => rowData.checkbox.data[idField]);
        rows.forEach((rowData, index) => {
            const tr = document.createElement("tr");
            const checkboxCell = document.createElement("td");
            const checkbox = document.createElement("input");
            checkbox.type = "checkbox";
            checkboxCell.appendChild(checkbox);
            tr.appendChild(checkboxCell);
            for (const jsonId of modalColumns) {
                const td = document.createElement("td");
                td.textContent = this._cellText(rowData, jsonId) || table.nullValuePlaceholder;
                tr.appendChild(td);
            }
            tr.addEventListener("click", () => {
                checkbox.checked = true;
                const reference = ids[index];
                const targets = ids.filter((id) => id !== reference);
                AddToSelection("reference", referenceSubtype, reference);
                AddToSelection("targets", targetsSubtype, targets.join(","));
                window.location.href = SuperpositionButton.WORKFLOW_URL;
            });
            tbody.appendChild(tr);
        });

        document.body.appendChild(modal);
        modal.style.display = "block";
    }

    /**
     * Builds the modal listing the selected items (styled by modal.css), replacing any modal from an earlier click.
     * The header shows the table's titles of the modal columns. The modal is removed when closed, either with its
     * close button or by clicking the backdrop.
     * @param {string[]} modalColumns - json ids of the columns listed after the checkbox column.
     * @returns {{modal: HTMLElement, tbody: HTMLElement}} The (not yet attached) modal and its table body.
     */
    _buildModal(modalColumns) {
        document.getElementById(SuperpositionButton.MODAL_ID)?.remove();

        const modal = document.createElement("div");
        modal.id = SuperpositionButton.MODAL_ID;
        modal.className = "modal";
        modal.addEventListener("click", (e) => { if (e.target === modal) modal.remove(); });

        const content = document.createElement("div");
        content.className = "modal-content";
        modal.appendChild(content);

        const close = document.createElement("button");
        close.className = "close";
        close.style.cssText = "float:right;display:inline;";
        close.setAttribute("aria-label", "Close");
        close.textContent = "×";
        close.addEventListener("click", () => modal.remove());

        const heading = document.createElement("h3");
        heading.textContent = "Pick reference from selection";
        const description = document.createElement("p");
        description.textContent = `Superposes the ${this.constructor.NOUN} selected in the browser to the reference clicked in this table`;
        content.append(close, heading, description, document.createElement("br"));

        const modalTable = document.createElement("table");
        modalTable.id = "superposition_modal_table"; // row hover and pointer styling in modal.css
        modalTable.className = "display compact";
        modalTable.style.width = "100%";
        const headerRow = modalTable.createTHead().insertRow();
        headerRow.appendChild(document.createElement("th")); // checkbox column
        const columns = this.tableManagerReference.columns;
        for (const jsonId of modalColumns) {
            const th = document.createElement("th");
            const column = columns.find((col) => col.json_id === jsonId);
            // Titles may contain HTML entities or markup (e.g. "Res (&Aring;)"); show them as the table header does
            th.innerHTML = column?.title || column?.exportHeaderOverride || jsonId;
            headerRow.appendChild(th);
        }
        const tbody = modalTable.createTBody();
        content.appendChild(modalTable);

        return { modal, tbody };
    }
}

/**
 * Superposes the selected experimental structures (checkbox data: pdb_code).
 */
class SuperposeStructuresButton extends SuperpositionButton {
    static ID_FIELD = "pdb_code";
    static REFERENCE_SUBTYPE = "structure";
    static TARGETS_SUBTYPE = "structure_many";
    static MODAL_COLUMNS = ["pdb", "uniprot", "gene", "protein", "receptor_family", "receptor_class",
                            "species_common_name", "state", "publication_date"];
    static NOUN = "structures";
}

/**
 * Superposes the selected models (checkbox data: selection_id, "<entry name>_<state name>").
 */
class SuperposeModelsButton extends SuperpositionButton {
    static ID_FIELD = "selection_id";
    static REFERENCE_SUBTYPE = "structure_model";
    static TARGETS_SUBTYPE = "structure_model_many";
    static MODAL_COLUMNS = ["uniprot", "gene", "protein", "receptor_family", "receptor_class",
                            "species_common_name", "version", "state", "method"];
    static NOUN = "models";
}

export { SuperpositionButton, SuperposeStructuresButton, SuperposeModelsButton };


class Categorical {
    /**
     * Stores the cell and row context and reads the category rules from the column settings.
     * @param {HTMLTableCellElement} cell - The cell element to style.
     * @param {*} cellData - The displayed value of the cell.
     * @param {Object} rowData - The full JSON payload of the row.
     * @param {number} rowIndex - The index of the row in the table.
     * @param {number} colIndex - The index of the column in the table.
     * @param {Object} tableManagerReference - The owning TableManager instance.
     * @param {Object} settings - Style settings. Expects `rules` (value to class name map) and optionally `source` (row property to check).
     * @param {string} columnJsonId - The column's JSON property name, used as the condition source when `settings.source` is not set.
     */
    constructor(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference, settings, columnJsonId) {
        this.columnJsonId = columnJsonId;
        this.cell = cell;
        this.cellData = cellData;
        this.rowData = rowData;
        this.rowIndex = rowIndex;
        this.colIndex = colIndex;
        this.tableManagerReference = tableManagerReference;
        this.rules = settings.rules || undefined; // Expecting a dictionary of value: className pairs
        this.conditionSource = settings.source || columnJsonId; // Default to columnJsonId if source is not provided

        if (!this.rules) {
            console.error(`Categorical cell style for column ${this.columnJsonId} is missing 'rules' in settings.`);
        }
        
    }

    /**
     * Adds the class name mapped to the row's condition source value to the cell.
     * Does nothing if the value has no matching rule.
     * @returns {void}
     */
    applyStyle() {
        // Settings is expected to be a dictionary where keys are the possible values of the condition source and values are the corresponding class names to apply.
        // conditionSource is the name of the property in rowData (i.e JSON payload) that contains the value to check against the settings.

        let sourceValue = this.rowData[this.conditionSource];
        
        if (sourceValue !== undefined && this.rules !== undefined && this.rules[sourceValue] !== undefined) {
            let className = this.rules[sourceValue];
            this.cell.classList.add(className);
        }    
    }
}

export { Categorical }


class NumericGradientGrayscale {
    /**
     * Stores the cell and row context and normalizes the condition source to an array.
     * @param {HTMLTableCellElement} cell - The cell element to style.
     * @param {*} cellData - The displayed value of the cell.
     * @param {Object} rowData - The full JSON payload of the row.
     * @param {number} rowIndex - The index of the row in the table.
     * @param {number} colIndex - The index of the column in the table.
     * @param {Object} tableManagerReference - The owning TableManager instance.
     * @param {Object} settings - Style settings, such as `source`, `shadingMin`, `shadingMax`, `valueClampMin`, `valueClampMax` and `invert`.
     * @param {string} columnJsonId - The column's JSON property name, used as the condition source when `settings.source` is not set.
     */
    constructor(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference, settings, columnJsonId) {
        this.columnJsonId = columnJsonId;
        this.cell = cell;
        this.cellData = cellData;
        this.rowData = rowData;
        this.rowIndex = rowIndex;
        this.colIndex = colIndex;
        this.tableManagerReference = tableManagerReference;
        this.settings = settings;
        this.conditionSource = settings.source || columnJsonId; // Default to columnJsonId if source is not provided
        this.conditionSource = Array.isArray(this.conditionSource) ? this.conditionSource : [this.conditionSource]; // Ensure source is an array
    }

    /**
     * Shades the cell once the column's numeric range is available.
     * @returns {void}
     */
    applyStyle() {
        // Every cell in the column awaits the same promise, so the range is computed or requested once.
        this._getColumnRange().then((range) => this._applyRange(range));
    }

    /**
     * Applies the grayscale shading to the cell using the given range.
     * @param {{min: number, max: number}|null} range - The column's numeric range, or null if unavailable.
     * @returns {void}
     */
    // Applies the shading once the range is known. A null range (e.g. failed fetch, no numeric data) leaves the cell unstyled.
    _applyRange(range) {
        if (range) {
            this._set_grayscale_style(this.cell, this.cellData, range.min, range.max, this.settings);
        }
    }

    /**
     * Retrieves the numeric range for this column, requesting it from the data source on first use.
     * @returns {Promise<{min: number, max: number}|null>} A promise of the column's range, cached per column on the table manager state.
     */
    // Returns a promise of the {min, max} range for this column, from the table manager's data source.
    // Ranges are cached on the table manager's state, keyed by column, so different columns
    // and different tables never share a range.
    _getColumnRange() {
        const state = this.tableManagerReference.state;
        if (!state.gradientRanges) {
            state.gradientRanges = {};
        }

        if (!(this.columnJsonId in state.gradientRanges)) {
            state.gradientRanges[this.columnJsonId] = this.tableManagerReference.dataSource.getRange(this.conditionSource);
        }

        return state.gradientRanges[this.columnJsonId];
    }

    /**
     * Calculates a grayscale shade for the cell value within the range and sets the cell's background color.
     * Values outside the clamp settings are clamped first. The cell is left unchanged if the value cannot be computed.
     * @param {HTMLTableCellElement} cell - The cell element to style.
     * @param {*} cellData - The value to shade, parsed as a number.
     * @param {number} rangeMin - The lower bound of the column range, used unless `valueClampMin` is set.
     * @param {number} rangeMax - The upper bound of the column range, used unless `valueClampMax` is set.
     * @param {Object} settings - Style settings for shading limits, value clamping and `invert`.
     * @returns {void}
     */
    _set_grayscale_style(cell, cellData, rangeMin, rangeMax, settings)
    {         
        let cellValue = null;
        let min = null;
        let max = null;
        let grayscaleValue = null;
        let shadingMin = 0;
        let shadingMax = 70;
        let valueClampMin = null;
        let valueClampMax = null;
        let invert = false;

        if (settings) {
            if (settings.shadingMin) {
                let parsedShadingMin = parseInt(settings.shadingMin);
                if (!isNaN(parsedShadingMin)) {
                    shadingMin = parsedShadingMin;
                }
            }
            if (settings.shadingMax) {
                let parsedShadingMax = parseInt(settings.shadingMax);
                if (!isNaN(parsedShadingMax)) {
                    shadingMax = parsedShadingMax;
                }
            }
            if (settings.valueClampMin) {
                let parsedClampMin = parseFloat(settings.valueClampMin);
                if (!isNaN(parsedClampMin)) {
                    valueClampMin = parsedClampMin;
                }
            }
            if (settings.valueClampMax) {
                let parsedClampMax = parseFloat(settings.valueClampMax);
                if (!isNaN(parsedClampMax)) {
                    valueClampMax = parsedClampMax;                    
                }
            }
            
            if (settings.invert) {
                if (settings.invert === 'true' || settings.invert === 'True' || settings.invert === '1') {
                    invert = true;
                }                
                else if (settings.invert === 'false' || settings.invert === 'False' || settings.invert === '0') {
                    invert = false;
                }
                else {
                    console.warn("Invalid value for 'invert' setting: " + settings.invert + ". Expected 'true', 'false', '1', or '0'. Defaulting to false.");
                }
            }
        }

        // Parse the cell value to a float, and apply clamping if the clamp settings are defined
        try {
            cellValue = parseFloat(cellData)
        
            // Apply clamping to the cell value if the clamp settings are defined
            if (valueClampMin !== null && cellValue < valueClampMin) {
                cellValue = valueClampMin;
            }

            if (valueClampMax !== null && cellValue > valueClampMax) {
                cellValue = valueClampMax;
            }

        } catch (error) {
            console.error("Failed to parse number from cell value during gradient calculation") 
        }
        
        // Parse the range min and max values to floats, handling any potential errors
        try {            
            if (valueClampMin !== null) {
                min = valueClampMin;
            }
            else {
                min = parseFloat(rangeMin)
            }
        } catch (error) {
            console.error("Failed to parse number from range min during gradient calculation") 
        }
        
        try {
            if (valueClampMax !== null) {
                max = valueClampMax;
            }
            else {
                max = parseFloat(rangeMax)
            }
        } catch (error) {
            console.error("Failed to parse number from range max during gradient calculation") 
        }

        // Calculate the grayscale value based on the cell value and the min/max range after any clamping
        try {
            let black = 0;
            let white = 255;

            let darkestRgb = Math.round(white - (white * (shadingMax / 100)));
            let lightestRgb = Math.round(white - (white * (shadingMin / 100)));
            let cellScaled = (cellValue - min) / (max - min);
            let cellScaledRgb = Math.round((lightestRgb-darkestRgb) * cellScaled);
            
            // Inverting makes the higher numeric values lighter and the lower numeric values darker, which is the opposite of the default behavior.
            if (invert) {
                grayscaleValue = Math.round(darkestRgb + cellScaledRgb);
            } else {
                grayscaleValue = Math.round(lightestRgb - cellScaledRgb);
            }
            
        } catch (error) {
            console.error("Failed to calculate grayscale value during gradient calculation") 
        }

        if (grayscaleValue !== null && !isNaN(grayscaleValue)) {            
            cell.style.backgroundColor = "rgb(" + grayscaleValue + "," + grayscaleValue + "," + grayscaleValue + ")";
            if (grayscaleValue < 150) {
                cell.style.color = "white";
            } else {
                cell.style.color = "black";
            }
        }
    }
}

export { NumericGradientGrayscale };


// This column class represents a data column definition for the table manager.
// It is responsible for managing the properties and behaviors of a specific column in the data table,
// including its data type, filtering capabilities, and rendering logic.



class Column{

    // The constructor takes a column specification object (colSpec) and a data type factory (dataTypeFactory) as parameters.
    // The column holds the specification properties itself, and owns a data type instance (this.type) created by the factory
    // from its data_type property. Rendering, filtering and cell behaviour are delegated to the data type, which keeps
    // a reference back to this column (this.column inside the data type) to read the specification.
    constructor(colSpec, dataTypeFactory) {
        //Assign all properties from colSpec to the Column instance
        Object.assign(this, { ... colSpec } )
        // Create the data type instance for this column based on the data_type property
        this.type = dataTypeFactory.createDataType(this);
    }

}

export { Column }


// This is the base class for the table manager's data sources.
// A data source hides whether the DataTable uses client-side or server-side processing: the TableManager picks
// ClientDataSource or ServerDataSource once at initialisation, and data types, cell styles and the TableManager
// itself ask it for column data and apply column filters through it, without checking the processing mode.
// All data methods return promises in both modes, so callers can always await them. They wait for tableManager.ready
// (the table's initial data) before reading the table, so they can be called at any point after the data source exists.

class DataSourceBase {

  /**
   * @param {Object} tableManagerReference - The TableManager that owns the DataTable and the cache.
   */
  constructor(tableManagerReference) {
    this.tableManagerReference = tableManagerReference;
  }

  /**
   * True for ServerDataSource. Only for the few places where the mode genuinely changes the caller's own logic
   * (e.g. the select filter filters on the raw value server-side but on the display text client-side).
   * @returns {boolean} True if the data source uses server-side processing.
   */
  get isServerSide() {
    return false;
  }

  /**
   * Configure client side caching of the AJAX response, if applicable. Abstract: implemented by the subclasses.
   * Does nothing by default.
   * @param {Object} dataTableOptions - The options for the DataTable; may be modified.
   */
  configureDataCache(dataTableOptions) {
    return;
  }

  /**
   * Gets the column's distinct raw values. Abstract: implemented by the subclasses.
   * @param {Object} column - The column (data type instance) to get options for.
   * @returns {Promise<Array>} The distinct raw values.
   * @throws {Error} Always, in the base class.
   */
  async getOptions(column) {
    throw new Error("getOptions not implemented");
  }

  /**
   * Gets the minimum and maximum over the given source columns. Abstract: implemented by the subclasses.
   * @param {string[]} sources - The json ids of the source columns.
   * @returns {Promise<{min: number, max: number}|null>} The range, or null if there are no numeric values or the
   *   request fails.
   * @throws {Error} Always, in the base class.
   */
  async getRange(sources) {
    throw new Error("getRange not implemented");
  }

  /**
   * Calls handler whenever the table's search (global or column) changes, at a point where the data methods already
   * answer for the new search. Abstract: implemented by the subclasses.
   * @param {Function} handler - Called with no arguments on each search change.
   * @throws {Error} Always, in the base class.
   */
  onSearchChange(handler) {
    throw new Error("onSearchChange not implemented");
  }

  /**
   * Gets the distinct value counts per column. Abstract: implemented by the subclasses.
   * @returns {Promise<{base: Object<string, number>, filtered: Object<string, number>}>} Counts keyed by json id, for
   *   the whole dataset (base) and for the rows matching the current search (filtered).
   * @throws {Error} Always, in the base class.
   */
  async getDistinctCounts() {
    throw new Error("getDistinctCounts not implemented");
  }

  /**
   * Gets the checkbox cell data of every row matching the current search and filters, regardless of pagination.
   * Abstract: implemented by the subclasses.
   * @param {Object} column - The checkbox column.
   * @param {AbortSignal} signal - Aborts the request when the caller no longer needs the result.
   * @returns {Promise<Array<{row_id: string, data: *}>>} The checkbox cell data of each matching row.
   * @throws {Error} Always, in the base class.
   */
  async getSearchSetRows(column, signal) {
    throw new Error("getSearchSetRows not implemented");
  }

  /**
   * Gets the row data of every row in the table's current order, regardless of pagination. Abstract: implemented by
   * the subclasses.
   * @param {boolean} applySearch - True for only the rows matching the current search and filters, false for all rows.
   * @returns {Promise<Array<Object>>} The row data of each row.
   * @throws {Error} Always, in the base class.
   */
  async getExportRows(applySearch) {
    throw new Error("getExportRows not implemented");
  }

  /**
   * Gets the row data of the rows with the given row ids (the row_id of their checkbox cells, e.g. the keys of
   * state.activeCheckBoxes), in the table's current order, whatever the current search, filters and pagination.
   * Abstract: implemented by the subclasses.
   * @param {Iterable<number|string>} rowIds - The row ids.
   * @param {AbortSignal} [signal] - Aborts the request when the caller no longer needs the result.
   * @returns {Promise<Array<Object>>} The row data of each row found; ids matching no row are skipped.
   * @throws {Error} Always, in the base class.
   */
  async getRowsById(rowIds, signal) {
    throw new Error("getRowsById not implemented");
  }

  /**
   * The table's checkbox column, whose cells hold each row's row_id.
   * @returns {Object} The checkbox column.
   * @throws {Error} If the table has no checkbox column.
   */
  _checkboxColumn() {
    const column = this.tableManagerReference.columns.find((col) => col.data_type === "checkbox");
    if (!column) {
      throw new Error("Rows can only be looked up by id in a table with a checkbox column");
    }
    return column;
  }

  /**
   * Row ids as distinct integers, matching the keys of state.activeCheckBoxes.
   * @param {Iterable<number|string>} rowIds - The row ids.
   * @returns {number[]} The distinct integer row ids.
   */
  _normaliseRowIds(rowIds) {
    return [...new Set([...rowIds].map((rowId) => Number.parseInt(rowId)))].filter(Number.isInteger);
  }

  /**
   * Builds the DataTables column search for a filter. Abstract: implemented by the subclasses.
   * @param {Object} column - The column (data type instance) to filter.
   * @param {Object} filter - The filter, in the form described for applyColumnFilter.
   * @returns {{value: *, regex: boolean, key: string}} The column search. key identifies the filter, so it can be
   *   compared with the column's current search to skip redraws that would change nothing.
   * @throws {Error} Always, in the base class.
   */
  _buildColumnSearch(column, filter) {
    throw new Error("_buildColumnSearch not implemented");
  }

  /**
   * Applies a filter to a column and redraws the table, unless the filter is unchanged or filters are being cleared
   * (the clear filters button redraws once after all filters have been cleared).
   * @param {Object} column - The column (data type instance) to filter.
   * @param {Object} filter - {type: "text", terms: [{value, contains}]} for exact or "contains" matches, or
   *   {type: "numericrange", min, max} (numbers) or {type: "daterange", min, max} (YYYY-MM-DD strings) with null for an open bound. No terms, or no bounds, clears the column's filter.
   * @returns {boolean} True if the filter changed and the table was redrawn.
   */
  applyColumnFilter(column, filter) {
    if (this.tableManagerReference.state.clearingFilters) {
      return false;
    }

    const search = this._buildColumnSearch(column, filter);
    const dataTableColumn = this.tableManagerReference.dataTableReference.column(column.col_idx);

    if (search.key === this._searchKey(dataTableColumn.search())) {
      return false;
    }

    dataTableColumn.search(search.value, search.regex).draw();
    return true;
  }

  /**
   * Gets the key of a column's current search value.
   * @param {string|Function|null} searchValue - The column's current search value.
   * @returns {string} The string itself, or the filterKey attached to a search function.
   */
  _searchKey(searchValue) {
    if (typeof searchValue === "function") {
      return searchValue.filterKey;
    }
    return searchValue || "";
  }
}

export { DataSourceBase };


// Data source for DataTables client-side processing.
// Column data is computed from the rows loaded into the DataTable, and column filters use DataTables' own search.


class ClientDataSource extends DataSourceBase {

  /**
   * Replaces the ajax option with a function that serves the rows from browser storage when a valid cached copy exists,
   * and otherwise fetches them and caches them. Active only when localStorageKey and localStorageDurationDays are set
   * and ajax is an object with a url. Storage is local storage, then session storage; if neither works the rows are
   * simply fetched each time. A cached copy older than localStorageDurationDays is cleared and fetched again.
   * @param {Object} dataTableOptions - The options for the DataTable; its ajax option is replaced.
   */
  configureDataCache(dataTableOptions) {
    const { localStorageKey, localStorageDurationDays, ajax } = dataTableOptions;
    if (!localStorageKey || !(localStorageDurationDays > 0) || !ajax || typeof ajax !== "object" || !ajax.url) {
      return;
    }

    const storageCache = new StorageCache(localStorageKey, localStorageDurationDays);

    // dataSrc names the property (dot separated path) holding the rows; "" means the response is the rows
    const dataSrc = typeof ajax.dataSrc === "string" ? ajax.dataSrc : "data";
    const extractRows = (json) => dataSrc === "" ? json : dataSrc.split(".").reduce((obj, key) => obj?.[key], json);

    dataTableOptions.ajax = (_requestData, callback, settings) => {
      const cachedRows = storageCache.get();
      if (cachedRows !== undefined) {
        callback({ data: cachedRows });
        return;
      }

      fetch(ajax.url, {
        method: ajax.type || "GET",
        headers: { Accept: "application/json" },
        credentials: "same-origin",
        cache: ajax.cache === false ? "no-store" : "default",
      })
        .then((resp) => {
          if (!resp.ok) {
            throw new Error(`${resp.status} ${resp.statusText}`);
          }
          return resp.json();
        })
        .then((json) => {
          const rows = extractRows(json);
          if (!Array.isArray(rows)) {
            throw new Error(`No row array found in the response at "${dataSrc}"`);
          }
          storageCache.set(rows);
          callback({ data: rows });
        })
        .catch((error) => {
          console.error("Fetching table data failed:", error);
          callback({ data: [] });
          $(settings.nTable).trigger("dt-error", [error]);
        });
    };
  }

  /**
   * Get a reference to the DataTables instance for the current table.
   * @returns {Object} The DataTables instance.
   */
  get _dataTable() {
    return this.tableManagerReference.dataTableReference;
  }

  // The data methods read the rows loaded into the DataTable, so each waits for the initial data first via the TableManager ready promise (it may be
  // called earlier, e.g. by a cell style while the first rows are rendered).

  /**
   * Gets the distinct values of a column from the loaded rows, sorted. For list columns these are the distinct items,
   * as for the server-side options endpoint, since list filters match item by item.
   * @param {Object} column - The column to get options for.
   * @returns {Promise<Array>} The distinct raw values.
   */
  async getOptions(column) {
    await this.tableManagerReference.ready;
    let data = this._dataTable.column(column.col_idx).data().toArray();
    if (column.type instanceof ListBase) {
      data = data.flatMap((value) => listItems(value));
    }
    return Array.from(new Set(data.map((value) => value?.content ?? value))).sort();
  }

  /**
   * Gets the minimum and maximum numeric value over the given source columns of the loaded rows.
   * @param {string[]} sources - The json ids of the source columns.
   * @returns {Promise<{min: number, max: number}|null>} The range, or null if there are no numeric values.
   */
  async getRange(sources) {
    await this.tableManagerReference.ready;
    let min = Number.POSITIVE_INFINITY;
    let max = Number.NEGATIVE_INFINITY;

    this._dataTable.rows().data().toArray().forEach((rowData) => {
      for (const source of sources) {
        const raw = rowData[source];
        if (raw === null || raw === undefined || raw === "") {
          continue;
        }
        const value = parseFloat(raw);
        if (Number.isFinite(value)) {
          min = Math.min(min, value);
          max = Math.max(max, value);
        }
      }
    });

    return Number.isFinite(min) && Number.isFinite(max) ? { min: min, max: max } : null;
  }

  /**
   * Calls handler whenever DataTables re-filters the loaded rows. The rows({search: "applied"}) used by the data
   * methods are up to date by then.
   * @param {Function} handler - Called with no arguments on each search change.
   */
  onSearchChange(handler) {
    this._dataTable.on("search.dt", () => handler());
  }

  /**
   * Counts the distinct values per column of the loaded rows. Computed each time: cheap, and always reflects global
   * search and fixed search filters.
   * @returns {Promise<{base: Object<string, number>, filtered: Object<string, number>}>} Counts keyed by the column's
   *   json id, for all loaded rows (base) and for the rows matching the current search (filtered).
   */
  async getDistinctCounts() {
    await this.tableManagerReference.ready;
    const table = this._dataTable

    /**
     * Counts the unique non-empty values in a column's cell data.
     * @param {Array} values - The cell data of the column.
     * @returns {number} The number of unique values.
     */
    const countUnique = (values) => {
        const uniqueValues = new Set()

        values.forEach((value) => {
            // Only count non-empty values
            if (value !== null && value !== undefined && value !== '') {
              // Convert value to string, or JSON string if it's an object
              // (there is a risk of the same objects having different string representation due to property order,
              // but this is a reasonable compromise for counting unique values quicky -- sorting object keys for every cell
              // would be too slow for large datasets)
                value = typeof value == 'object' ?  JSON.stringify(value) : String(value)
                uniqueValues.add(value)
            }
        })

        return uniqueValues.size
    }

    // Calculate unique counts for each column in both base and filtered datasets, keyed by the column's data source
    // (the json_id for columns generated from the column specifications)
    const uniqueValuesByColumn = {
        'base': {},
        'filtered': {}
    }

    table.columns().every(function () {
        // Here object 'this' refers to the column in the DataTables API context
        const columnName = this.dataSrc()

        if ((typeof columnName === 'string' || typeof columnName === 'number') && columnName !== 'checkbox') { // Exclude checkbox columns from unique value counts
            uniqueValuesByColumn.base[columnName] = countUnique(this.data().toArray())
            uniqueValuesByColumn.filtered[columnName] = countUnique(table.column(this.index(), { search: 'applied' }).data().toArray())
        }
    })

    return uniqueValuesByColumn
  }

  /**
   * Gets the checkbox cell data of every row matching the current search and filters, from the loaded rows.
   * @param {Object} column - The checkbox column.
   * @param {AbortSignal} signal - Not used: client-side rows are already loaded, so there is no request to abort.
   * @returns {Promise<Array<{row_id: string, data: *}>>} The checkbox cell data of each matching row.
   */
  async getSearchSetRows(column, signal) {
    await this.tableManagerReference.ready;
    return this._dataTable.rows({ search: "applied" }).data().toArray().map((rowData) => rowData[column.json_id]);
  }

  /**
   * Gets the row data of every row in the table's current order, from the loaded rows.
   * @param {boolean} applySearch - True for only the rows matching the current search and filters, false for all rows.
   * @returns {Promise<Array<Object>>} The row data of each row.
   */
  async getExportRows(applySearch) {
    await this.tableManagerReference.ready;
    return this._dataTable.rows({ search: applySearch ? "applied" : "none", order: "applied" }).data().toArray();
  }

  /**
   * Gets the row data of the rows with the given row ids, in the table's current order, from the loaded rows
   * (including rows hidden by the current search and filters).
   * @param {Iterable<number|string>} rowIds - The row ids.
   * @param {AbortSignal} [signal] - Not used: client-side rows are already loaded, so there is no request to abort.
   * @returns {Promise<Array<Object>>} The row data of each row found.
   */
  async getRowsById(rowIds, signal) {
    await this.tableManagerReference.ready;
    const column = this._checkboxColumn();
    const ids = new Set(this._normaliseRowIds(rowIds));
    if (ids.size === 0) {
      return [];
    }
    return this._dataTable.rows({ search: "none", order: "applied" }).data().toArray()
      .filter((rowData) => ids.has(Number.parseInt(rowData[column.json_id]?.row_id)));
  }

  /**
   * Builds the DataTables column search for a filter.
   * @param {Object} column - The column (data type instance) to filter.
   * @param {Object} filter - {type: "text", terms: [{value, contains}]} , {type: "numericrange", min, max} or {type: "daterange", min, max}.
   * @returns {{value: *, regex: boolean, key: string}} The column search. key identifies the filter.
   * @throws {Error} If the filter type is unknown.
   */
  _buildColumnSearch(column, filter) {
    if (filter.type === "text") {
      if (column.type instanceof ListBase) {
        return this._buildListTextSearch(column, filter.terms);
      }
      const search = this._buildTextSearch(filter.terms);
      return { ...search, key: search.value };
    }
    if (filter.type === "numericrange") {
      return this._buildNumericRangeSearch(column, filter.min, filter.max);
    }
    if (filter.type === "daterange") {
      return this._buildDateRangeSearch(column, filter.min, filter.max);
    }
    throw new Error(`Unknown filter type: ${filter.type}`);
  }

  /**
   * Builds a date range search, like {@link ClientDataSource#_buildNumericRangeSearch} but comparing ISO dates (YYYY-MM-DD),
   * which order correctly as strings. Cells that are not ISO dates (e.g. blank cells) are excluded while a bound is set.
   * @param {Object} column - The column (data type instance) to filter.
   * @param {string|null} min - The inclusive lower bound, or null for an open bound.
   * @param {string|null} max - The inclusive upper bound, or null for an open bound.
   * @returns {{value: string|Function, regex: boolean, key: string}} The column search. With no bounds, an empty search.
   */
  _buildDateRangeSearch(column, min, max) {
    if (min === null && max === null) {
      return { value: "", regex: false, key: "" };
    }

    const rangeSearch = (searchData, rowData) => {
      const value = rowData[column.json_id];
      if (typeof value !== "string" || !/^\d{4}-\d{2}-\d{2}$/.test(value)) {
        return false;
      }
      return (min === null || min <= value) && (max === null || value <= max);
    };
    rangeSearch.filterKey = JSON.stringify({ min: min, max: max });

    return { value: rangeSearch, regex: false, key: rangeSearch.filterKey };
  }

  /**
   * Builds DataTables' own search for text terms. A single exact value is a plain search; several values (ORed with
   * "|") or any contains match need a regex. No terms gives an empty search (no filter).
   * @param {Array<{value: string, contains: boolean}>} terms - The terms to match.
   * @returns {{value: string, regex: boolean}} The DataTables search value and whether it is a regex.
   * Exact terms are anchored (^...$) so "D₄" does not also match "FZD₄".
   */
  _buildTextSearch(terms) {
    if (terms.length === 0) {
      return { value: "", regex: false };
    }
    // Note: a plain (non-regex) DataTables search is a substring match, so even a single exact term needs an anchored regex.

    /** Helper function to escape regex special characters in a value */    
    const escape = (value) => String(value).replace(/[.*+?^${}()|[\]\\]/g, '\\$&');
    
    const value = terms
      .map(({ value, contains }) => contains
        ? "(.*" + escape(value) + ".*)" // wildcards for "contains" search
        : "(^" + escape(value) + "$)") // anchors for "exact match" search
      .join("|");
    // regex always true for any multi-term searches as they use | (or) operator, 
    // and for single-term searches with the "contains" flag (which need wildcards).
    return { value: value, regex: true };
  }

  /**
   * Builds a text search for a list column that matches item by item, as the server does for JSON list columns: a row
   * matches an exact term when one of its items equals it, and a contains term when one of its items contains it
   * (case-insensitively). Terms never match across two items or the separator. Term values are normalised by the
   * filters, and are compared with the items' normalised text.
   * @param {Object} column - The list column to filter.
   * @param {Array<{value: string, contains: boolean}>} terms - The terms to match, ORed.
   * @returns {{value: string|Function, regex: boolean, key: string}} The column search. With no terms, an empty search.
   */
  _buildListTextSearch(column, terms) {
    if (terms.length === 0) {
      return { value: "", regex: false, key: "" };
    }

    const exact = new Set(terms.filter((term) => !term.contains).map((term) => String(term.value)));
    const contains = terms.filter((term) => term.contains).map((term) => String(term.value).toLowerCase());

    const listSearch = (searchData, rowData) => column.type.itemSearchTexts(rowData[column.json_id]).some((item) =>
      exact.has(item) || contains.some((value) => item.toLowerCase().includes(value)));
    listSearch.filterKey = JSON.stringify(terms);

    return { value: listSearch, regex: false, key: listSearch.filterKey };
  }

  /**
   * Builds a range search. The range is a search function on the column, so clearing the column's search (e.g. the
   * clear filters button) also clears the range. Non-numeric cells (e.g. blank cells) are excluded while a bound is set.
   * @param {Object} column - The column (data type instance) to filter.
   * @param {number|null} min - The lower bound, or null for an open bound.
   * @param {number|null} max - The upper bound, or null for an open bound.
   * @returns {{value: string|Function, regex: boolean, key: string}} The column search. With no bounds, an empty search.
   */
  _buildNumericRangeSearch(column, min, max) {
    if (min === null && max === null) {
      return { value: "", regex: false, key: "" };
    }

    /**
     * DataTables search function that tests a row's value against the bounds.
     * @param {*} searchData - The DataTables search data (unused).
     * @param {Object} rowData - The row's data, keyed by json id.
     * @returns {boolean} True if the row's value is numeric and within the bounds.
     */
    const rangeSearch = (searchData, rowData) => {
      const value = parseFloat(rowData[column.json_id]);
      if (isNaN(value)) {
        return false;
      }
      return (min === null || min <= value) && (max === null || value <= max);
    };
    rangeSearch.filterKey = JSON.stringify({ min: min, max: max });

    return { value: rangeSearch, regex: false, key: rangeSearch.filterKey };
  }
}

export { ClientDataSource };


// Data source for DataTables server-side processing.
// Column data comes from endpoints at fixed extensions of the table's AJAX URL (PATHS), and column filters are sent
// to the server as JSON in the column search value. Requests that depend on the current search send the parameters
// of the table's last data request (dt.ajax.params()), so they match the rows the table shows.


class ServerDataSource extends DataSourceBase {

  // Endpoint extensions of the table's AJAX URL
  static PATHS = {
    /**
     * Endpoint extension for a column's distinct values.
     * @param {string} column - The column's json id.
     * @returns {string} The path, relative to the AJAX URL.
     */
    options: (column) => `/options/${encodeURIComponent(column)}/`,
    /**
     * Endpoint extension for a column's min and max values.
     * @param {string} column - The column's json id.
     * @returns {string} The path, relative to the AJAX URL.
     */
    range: (column) => `/range/${encodeURIComponent(column)}/`,
    /**
     * Endpoint extension for the distinct value counts of all columns.
     * @returns {string} The path, relative to the AJAX URL.
     */
    counts: () => `/countdistinct`,
  };

  // Data request parameters that don't affect which rows match the search
  static NON_SEARCH_PARAMS = /^(draw|start|length|order\[.*)$/;

  // Data request parameters holding the global and column search values
  static SEARCH_VALUE_PARAMS = /^(search|columns\[\d+\]\[search\])\[value\]$/;

  /**
   * True for ServerDataSource.
   * @returns {boolean} Always true.
   */
  get isServerSide() {
    return true;
  }

  /**
   * Fetch a reference to the DataTable instance for the current table.
   * @returns {Object} The DataTables instance.
   */
  get _dataTable() {
    return this.tableManagerReference.dataTableReference;
  }

  /**
   * Calls handler when the search changes. DataTables fires search before it builds the request for the new search, so
   * ajax.params() would still hold the previous request's parameters. preXhr fires once they are set; requests that
   * only page or reorder the rows (same search query) are skipped.
   * @param {Function} handler - Called with no arguments on each search change.
   */
  onSearchChange(handler) {
    let lastSearchQuery = this._currentSearchQuery();
    this._dataTable.on("preXhr.dt", () => {
      const searchQuery = this._currentSearchQuery();
      if (searchQuery !== lastSearchQuery) {
        lastSearchQuery = searchQuery;
        handler();
      }
    });
  }

  /**
   * Gets the distinct values of a column from the server, cached per column. Resolves to an empty array if the request
   * fails.
   * @param {Object} column - The column (data type instance) to get options for.
   * @returns {Promise<Array>} The distinct raw values.
   */
  async getOptions(column) {
    await this.tableManagerReference.ready;
    const cacheKey = { type: 'columnOptions', columnId: column.json_id };

    // Check cache first
    const cachedData = this.tableManagerReference.cache.get(cacheKey);
    if (cachedData !== undefined) {
      return cachedData;
    }

    try {
      const data = await this._fetchJson(this._url(ServerDataSource.PATHS.options(column.json_id)));

      // Store in cache before returning
      this.tableManagerReference.cache.push(cacheKey, data);

      return data;
    } catch (error) {
      console.error(`Error fetching column options for ${column.json_id}:`, error);
      return [];
    }
  }

  /**
   * Gets the minimum and maximum over the given source columns from the server. Never rejects.
   * @param {string[]} sources - The json ids of the source columns.
   * @returns {Promise<{min: number, max: number}|null>} The range, or null if there are no numeric values or any range
   *   request fails.
   */
  async getRange(sources) {
    try {
      await this.tableManagerReference.ready;
      const ranges = await Promise.all(sources.map((source) => this._fetchJson(this._url(ServerDataSource.PATHS.range(source)))));

      let min = Number.POSITIVE_INFINITY;
      let max = Number.NEGATIVE_INFINITY;
      for (const range of ranges) {
        const rangeMin = parseFloat(range.min);
        const rangeMax = parseFloat(range.max);
        if (Number.isFinite(rangeMin)) min = Math.min(min, rangeMin);
        if (Number.isFinite(rangeMax)) max = Math.max(max, rangeMax);
      }

      return Number.isFinite(min) && Number.isFinite(max) ? { min: min, max: max } : null;
    } catch (error) {
      console.error(`Failed to retrieve min/max values for ${sources}:`, error);
      return null;
    }
  }

  /**
   * Gets the distinct value counts per column from the server, cached per complete request URL. The URL includes the
   * current search, so any change that alters the counts misses the cache.
   * @returns {Promise<{base: Object<string, number>, filtered: Object<string, number>}>} Counts keyed by json id, for
   *   the whole dataset (base) and for the rows matching the current search (filtered).
   */
  async getDistinctCounts() {
    await this.tableManagerReference.ready;
    // Key on the complete request (endpoint plus every search parameter) so any change that alters the counts misses the cache
    const requestUrl = this._url(ServerDataSource.PATHS.counts(), this._currentSearchQuery());
    const cacheKey = { type: 'columnCounts', url: requestUrl };

    let counts = this.tableManagerReference.cache.get(cacheKey);
    if (!counts) {
      counts = await this._fetchJson(requestUrl);
      this.tableManagerReference.cache.push(cacheKey, counts);
    }
    return counts;
  }

  /**
   * Gets the checkbox cell data of every row matching the current search and filters, from the server.
   * @param {Object} column - The checkbox column.
   * @param {AbortSignal} signal - Aborts the request when the caller no longer needs the result.
   * @returns {Promise<Array<{row_id: string, data: *}>>} The checkbox cell data of each matching row.
   */
  async getSearchSetRows(column, signal) {
    await this.tableManagerReference.ready;
    // The search set uses the column's options endpoint with the current search parameters: for the checkbox
    // column the server returns each matching row's checkbox data ({json_id: {row_id, data}}) instead of distinct values.
    const rows = await this._fetchJson(this._url(ServerDataSource.PATHS.options(column.json_id), this._currentSearchQuery()), signal);
    return rows.map((row) => row[column.json_id]);
  }

  /**
   * Gets the row data of every row in the table's current order from the server, by repeating the table's last data
   * request without pagination (length=-1). For all rows the global and column searches are cleared; scope parameters
   * added by ajax.data (such as the PDB table's effector) are kept.
   * @param {boolean} applySearch - True for only the rows matching the current search and filters, false for all rows.
   * @returns {Promise<Array<Object>>} The row data of each row.
   */
  async getExportRows(applySearch) {
    await this.tableManagerReference.ready;
    const query = this._getLatestRequestQueryParams();
    query.set("start", "0");
    query.set("length", "-1");
    if (!applySearch) {
      for (const key of [...query.keys()]) {
        if (ServerDataSource.SEARCH_VALUE_PARAMS.test(key)) {
          query.set(key, "");
        }
      }
    }

    const json = await this._fetchJson(this._url("", query.toString()));
    return json.data;
  }

  /**
   * Gets the row data of the rows with the given row ids, in the table's current order, from the server. Repeats the
   * table's last data request without pagination, with every search cleared and the checkbox column filtered to the
   * row ids (the server matches them against the primary key). Scope parameters added by ajax.data (such as the PDB
   * table's effector) are kept.
   * @param {Iterable<number|string>} rowIds - The row ids.
   * @param {AbortSignal} [signal] - Aborts the request when the caller no longer needs the result.
   * @returns {Promise<Array<Object>>} The row data of each row found.
   */
  async getRowsById(rowIds, signal) {
    await this.tableManagerReference.ready;
    const column = this._checkboxColumn();
    const ids = this._normaliseRowIds(rowIds);
    if (ids.length === 0) {
      return [];
    }

    const query = this._getLatestRequestQueryParams();
    query.set("start", "0");
    query.set("length", "-1");
    for (const key of [...query.keys()]) {
      if (ServerDataSource.SEARCH_VALUE_PARAMS.test(key)) {
        query.set(key, "");
      }
    }

    // The checkbox column's index in the request, or a new column entry if it was not sent
    const columnIndexes = [...query.keys()]
      .map((key) => key.match(/^columns\[(\d+)\]\[data\]$/))
      .filter((match) => match)
      .map((match) => Number.parseInt(match[1]));
    let index = columnIndexes.find((i) => query.get(`columns[${i}][data]`) === column.json_id);
    if (index === undefined) {
      index = columnIndexes.length > 0 ? Math.max(...columnIndexes) + 1 : 0;
      query.set(`columns[${index}][data]`, column.json_id);
    }
    query.set(`columns[${index}][search][value]`, JSON.stringify({ in: ids }));

    const json = await this._fetchJson(this._url("", query.toString()), signal);
    return json.data;
  }

  // Server-side filters are JSON objects the server reads directly, so values are matched exactly as given (no regex
  // escaping or parsing). Keys are always present, in a fixed order, so the same filter always gives the same string
  // and can be compared with the current search value. An empty filter gives an empty search (no filter).
  /**
   * Builds the column search as a JSON string the server reads directly.
   * @param {Object} column - The column (data type instance) to filter.
   * @param {Object} filter - {type: "text", terms: [{value, contains}]} , {type: "numericrange", min, max} or {type: "daterange", min, max}.
   * @returns {{value: string, regex: boolean, key: string}} The column search. An empty filter gives an empty value.
   * @throws {Error} If the filter type is unknown.
   */
  _buildColumnSearch(column, filter) {
    let value = "";

    if (filter.type === "text") {
      if (filter.terms.length > 0) {
        const textFilter = { in: [], contains: [] };
        filter.terms.forEach(({ value, contains }) => (contains ? textFilter.contains : textFilter.in).push(String(value)));
        value = JSON.stringify(textFilter);
      }
    } else if (filter.type === "numericrange" || filter.type === "daterange") {
      if (filter.min !== null || filter.max !== null) {
        value = JSON.stringify({ min: filter.min, max: filter.max });
      }
    } else {
      throw new Error(`Unknown filter type: ${filter.type}`);
    }

    return { value: value, regex: false, key: value };
  }

  /**
   * Gets the last data request's parameters as a query string, encoded as DataTables sent them (jQuery's $.param, after
   * any ajax.data additions such as the PDB table's effector), without the draw, paging and ordering parameters.
   * @returns {string} The query string, or an empty string before the first request.
   */
  _currentSearchQuery() {
    const query = this._getLatestRequestQueryParams();
    for (const key of [...query.keys()]) {
      if (ServerDataSource.NON_SEARCH_PARAMS.test(key)) {
        query.delete(key);
      }
    }
    return query.toString();
  }

  /**
   * Gets every parameter of the last data request, encoded as DataTables sent them (jQuery's $.param, after any
   * ajax.data additions).
   * @returns {URLSearchParams} The parameters, empty before the first request.
   */
  _getLatestRequestQueryParams() {
    const params = this._dataTable.ajax.params();
    if (params == null) {
      return new URLSearchParams();
    }
    return new URLSearchParams(typeof params === "string" ? params : $.param(params));
  }

  /**
   * Builds a request URL from the table's AJAX URL.
   * @param {string} path - The endpoint path, appended to the AJAX URL.
   * @param {string} [queryString] - The query string to append, if any.
   * @returns {string} The full request URL.
   */
  _url(path, queryString) {
    const url = this._dataTable.ajax.url() + path;
    return queryString ? url + "?" + queryString : url;
  }

  /**
   * Fetches a URL and parses the response as JSON.
   * @param {string} url - The URL to fetch.
   * @param {AbortSignal} [signal] - Aborts the request when signalled.
   * @returns {Promise<*>} The parsed JSON response.
   * @throws {Error} If the response status is not OK.
   */
  async _fetchJson(url, signal) {
    const response = await fetch(url, { signal });
    if (!response.ok) {
      throw new Error(`HTTP error when fetching ${url}! Status: ${response.status}`);
    }
    return response.json();
  }
}

export { ServerDataSource };


// Browser storage cache for the client-side data table's AJAX response.
// Entries are written to local storage, falling back to session storage; if neither is usable the cache is skipped.

class StorageCache {

  /**
   * @param {string} key - The storage key the entry is kept under.
   * @param {number} durationDays - How many days an entry stays valid after it was stored.
   */
  constructor(key, durationDays) {
    this.key = key;
    this.durationMs = durationDays * 24 * 60 * 60 * 1000;
  }

  /**
   * Gets the available storage areas, in order of preference. Accessing a storage area can throw (e.g. when blocked by browser settings).
   * @returns {Storage[]} The storage areas that can be accessed.
   */
  _storages() {
    const storages = [];
    for (const name of ["localStorage", "sessionStorage"]) {
      try {
        storages.push(window[name]);
      } catch {
        // storage blocked, skip it
      }
    }
    return storages;
  }

  /**
   * Gets the cached data. An expired or unreadable entry is cleared.
   * @returns {*} The cached data, or undefined if there is no valid entry.
   */
  get() {
    for (const storage of this._storages()) {
      try {
        const raw = storage.getItem(this.key);
        if (raw === null) {
          continue;
        }
        const entry = JSON.parse(raw);
        if (StorageCache._isEntry(entry) && Date.now() <= entry.expires) {
          return entry.data;
        }
        storage.removeItem(this.key); // expired
      } catch {
        this._remove(storage); // corrupt entry or inaccessible storage
      }
    }
    return undefined;
  }

  /**
   * Stores the data in the first storage area that accepts it (e.g. local storage may be full or disabled).
   * @param {*} data - The JSON serialisable data to cache.
   * @returns {boolean} True if the data was stored.
   */
  set(data) {
    let serialised;
    try {
      serialised = JSON.stringify({ tablemanagerCache: true, expires: Date.now() + this.durationMs, data: data });
    } catch {
      return false;
    }

    for (const storage of this._storages()) {
      try {
        storage.setItem(this.key, serialised);
        this._clearOthers(storage);
        return true;
      } catch {
        // Storage is probably full: free the space held by expired entries and try once more
        try {
          this._evictExpired(storage);
          storage.setItem(this.key, serialised);
          this._clearOthers(storage);
          return true;
        } catch {
          this._remove(storage); // don't leave a stale entry behind when the new one does not fit
        }
      }
    }
    return false;
  }

  /**
   * Whether a parsed storage value is a cache entry written by this class.
   * @param {*} entry - The parsed value.
   * @returns {boolean} True if it has the cache entry shape.
   */
  static _isEntry(entry) {
    return !!entry && entry.tablemanagerCache === true && typeof entry.expires === "number";
  }

  /**
   * Removes every expired cache entry (of any key) from a storage area. Values not written by this class are left alone.
   * @param {Storage} storage - The storage area to sweep.
   */
  _evictExpired(storage) {
    const now = Date.now();
    const expiredKeys = [];
    for (let i = 0; i < storage.length; i++) {
      const key = storage.key(i);
      try {
        const entry = JSON.parse(storage.getItem(key));
        if (StorageCache._isEntry(entry) && now > entry.expires) {
          expiredKeys.push(key);
        }
      } catch {
        // not JSON, so not ours
      }
    }
    expiredKeys.forEach((key) => storage.removeItem(key)); // removed after iterating, as removal shifts the indexes
  }

  /** Removes the entry from every storage area. */
  clear() {
    this._storages().forEach((storage) => this._remove(storage));
  }

  _clearOthers(keep) {
    this._storages().filter((storage) => storage !== keep).forEach((storage) => this._remove(storage));
  }

  _remove(storage) {
    try {
      storage.removeItem(this.key);
    } catch {
      // nothing more can be done
    }
  }
}

export { StorageCache };


// This is the base class for all data types used in the table manager.
// It provides a common interface and default implementations for methods 
// that can be overridden by subclasses to provide specific functionality for each data type.
// Each column owns one data type instance (column.type). The column specification is read through this.column;
// "this" inside a data type is always the data type instance.
// The column's filter is a separate object (this.filter, see filters/filterbase.js), chosen with the data type in the
// data type factory, so the same data type can be filtered in different ways.


/**
 * Base class for the data types used by the table manager. Each column owns one instance, which controls how the
 * column's cells are rendered, formatted and interacted with. Filtering is handed to the filter the instance owns.
 * Subclasses override the methods they need.
 */
class DataTypeBase {
  /**
   * @param {Object} column - The column specification this data type belongs to.
   * @param {Function|null} [filterClass=null] - The filter class for the column (a FilterBase subclass), or null for
   * no filter. It is constructed with this data type.
   */
  constructor(column, filterClass = null) {
    this.column = column;
    this.filter = filterClass ? new filterClass(this) : null;
  }

  /**
   * Creates the filter control for the column header, using the column's filter. Runs while the header is built,
   * before the DataTable exists.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   * @returns {HTMLElement|HTMLElement[]|false} The filter element(s), or false if the column has no filter or does
   * not allow filtering.
   */
  createFilterInterface(tableManagerReference) {
    if (!this.column.allow_filter || !this.filter) {
      return false;
    }
    return this.filter.createInterface(tableManagerReference);
  }

  /**
   * Hook for setup that needs the DataTable but not its data, such as initialising filter plugins. Runs right after the
   * DataTable is created, with the header in the DOM. The default runs the filter's hook.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   */
  afterTableCreated(tableManagerReference) {
    this.filter?.afterTableCreated(tableManagerReference);
  }

  /**
   * Hook for setup that needs the initial table data, such as populating filter options. Runs once the table manager's
   * ready promise has resolved. The default runs the filter's hook.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   * @returns {Promise<void>|void} A promise if the setup is asynchronous.
   */
  afterDataLoaded(tableManagerReference) {
    return this.filter?.afterDataLoaded(tableManagerReference);
  }

  /**
   * The text of a cell value as the user reads it. Used by the filters for option labels and comparisons. The default
   * converts the value to a string. Text-based data types override it.
   * @param {*} v - The cell value.
   * @returns {string} The plain text, or an empty string if the value is null or undefined.
   */
  plainText(v) {
    return v === null || v === undefined ? "" : String(v);
  }

  /**
   * The normalised plain text of a cell value, used wherever values are searched or compared (see normalizeForSearch).
   * @param {*} v - The cell value.
   * @returns {string} The normalised plain text.
   */
  searchText(v) {
    return normalizeForSearch(this.plainText(v));
  }

  /**
   * The text of a filter option, as returned by the data source's getOptions. Options are cell values, so the default
   * is plainText. List types override it, as their options are single items.
   * @param {*} option - The option value.
   * @returns {string} The option's plain text.
   */
  optionText(option) {
    return this.plainText(option);
  }

  //---------------------------------------------------------------------------------//
  //  Rendering. dataTableRenderer handles empty values, then hands each render type  //
  //  to a hook: displayValue, searchValue or sortValue. Subclasses override the      //
  //  hooks rather than dataTableRenderer.                                            //
  //---------------------------------------------------------------------------------//

  /**
   * Renders cell data for display, search, ordering and type detection. Empty values (see isEmpty) display the
   * table's nullValuePlaceholder. Otherwise the display type uses displayValue, the sort and type types use sortValue,
   * and the filter type uses searchValue.
   * @param {*} data - The cell data.
   * @param {string} type - The DataTables render type: "display", "filter", "sort" or "type".
   * @param {*} row - The full row data.
   * @param {Object} meta - The DataTables cell metadata.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   * @returns {*} The rendered value for the render type.
   */
  dataTableRenderer(data, type, row, meta, tableManagerReference) {
    if (type === "display") {
      return this.isEmpty(data) ? tableManagerReference.nullValuePlaceholder : this.displayValue(data, tableManagerReference);
    }
    if (type === "sort" || type === "type") {
      return this.sortValue(data);
    }
    return this.searchValue(data);
  }

  /**
   * Whether a cell has no value, so it displays the nullValuePlaceholder and exports as a blank cell. The default treats
   * null and undefined as empty. List types also treat an empty list as empty.
   * @param {*} data - The cell data.
   * @returns {boolean} True if the cell has no value.
   */
  isEmpty(data) {
    return data === null || data === undefined;
  }

  /**
   * The markup (or value) displayed for a cell that is not empty. The default returns the data unchanged.
   * @param {*} data - The cell data.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   * @returns {*} The display value.
   */
  displayValue(data, tableManagerReference) {
    return data;
  }

  /**
   * The value searched by the table's search and column filters. The default returns the data unchanged.
   * @param {*} data - The cell data.
   * @returns {*} The search value.
   */
  searchValue(data) {
    return data;
  }

  /**
   * The value the column orders by, also used for DataTables' type detection. The default is the search value.
   * @param {*} data - The cell data.
   * @returns {*} The sort value.
   */
  sortValue(data) {
    return this.searchValue(data);
  }

  /**
   * The value a cell exports with. The default returns "" for empty cells (see isEmpty), so the export has a blank cell
   * rather than the nullValuePlaceholder, which is only for display. Otherwise it returns the cell's plainText.
   * Override it when the export should differ from the plain text, e.g. to export a number as a number.
   * @param {*} cellData - The cell data.
   * @param {*} rowData - The full row data.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   * @returns {*} The value to export.
   */
  exportValue(cellData, rowData, tableManagerReference) {
    return this.isEmpty(cellData) ? "" : this.plainText(cellData);
  }

  /**
   * Runs once a cell has been rendered: applies formatting, attaches event handlers, then runs any cell injectors.
   * @param {HTMLElement} cell - The rendered table cell.
   * @param {*} cellData - The cell data.
   * @param {*} rowData - The full row data.
   * @param {number} rowIndex - The index of the row.
   * @param {number} colIndex - The index of the column.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   */
  postCreationTasks(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference) {
    //apply any cell formatting or styling after the cell has been created and rendered in the DataTable.
    this.cellFormatting(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference);
    
    // Call the eventHookup method to allow subclasses to attach event listeners or perform other actions on the cell.
    this.eventHookup(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference);

    // Call the injectorProcessing method to allow subclasses to perform any additional processing or modifications on the cell after it has been created and rendered in the DataTable.
    this.injectorProcessing(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference);

  }

  /**
   * Runs the injectors named in the column's cellInjectors property against the cell. Injector names are looked up in
   * the table manager's cellInjectors registry. Unknown names are logged and skipped.
   * @param {HTMLElement} cell - The rendered table cell.
   * @param {*} cellData - The cell data.
   * @param {*} rowData - The full row data.
   * @param {number} rowIndex - The index of the row.
   * @param {number} colIndex - The index of the column.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   */
  injectorProcessing(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference) {
    // This method collects the names of any injector functions specified in the cellInjectors property of the column definition
    // and calls them to perform any additional processing or modifications on the cell after it has been created and rendered in the DataTable.
    if (this.column.cellInjectors) {
      const injectorNames = Array.isArray(this.column.cellInjectors) ? this.column.cellInjectors : [];

      for (let injectorName of injectorNames) {
        injectorName = injectorName.trim();
        if (!injectorName) {
          continue;
        }
        let injectorFunction = tableManagerReference.cellInjectors.getInjector(injectorName);
        if (injectorFunction === undefined) {
          console.error(`Injector function ${injectorName} not found in cellInjectors registry.`);
          continue;
        }
        injectorFunction(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference);
      }
    }
  }

  /**
   * Hook for attaching event listeners to a rendered cell. The default does nothing.
   * @param {HTMLElement} cell - The rendered table cell.
   * @param {*} cellData - The cell data.
   * @param {*} rowData - The full row data.
   * @param {number} rowIndex - The index of the row.
   * @param {number} colIndex - The index of the column.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   */
  eventHookup(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference) {
    // This method can be overridden by subclasses to attach event listeners or perform other actions on the cell after it has been created and rendered in the DataTable.
  }

  /**
   * Applies the column's cell styling: a cellStyler object if one is set, otherwise the cssClassCell class. Also mirrors
   * the column group boundary borders onto the cell.
   * @param {HTMLElement} cell - The rendered table cell.
   * @param {*} cellData - The cell data.
   * @param {*} rowData - The full row data.
   * @param {number} rowIndex - The index of the row.
   * @param {number} colIndex - The index of the column.
   * @param {Object} tableManagerReference - The table manager that owns the table.
   */
  cellFormatting(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference) {
    const column = this.column;

    // Handle new cellStyler JSON format
    if (column.cellStyler && typeof column.cellStyler === 'object') {
      const styler = tableManagerReference.cellStyleFactory.getStyler(
        column.cellStyler,
        cell,
        cellData,
        rowData,
        rowIndex,
        colIndex,
        tableManagerReference,
        column.json_id
      );
      styler.applyStyle();
    } else if (column.cssClassCell && typeof column.cssClassCell === 'string') {
      // Static CSS class
      cell.classList.add(column.cssClassCell);
    }

    // Mirror the column group boundary borders of the header onto the body cell.
    // The DataTable reference is not assigned until the table has been constructed, so fall back to the column's default visibility.
    const dataTable = tableManagerReference.dataTableReference;
    const isVisible = (col) => dataTable ? dataTable.column(col.col_idx).visible() : col.visible !== false;
    tableManagerReference.annotateColumnGroupBoundaries(cell, column, tableManagerReference.columns, isVisible);
  }


}

export { DataTypeBase };


// This is the base class for the data types whose cells hold a list of values, e.g. "textlist" and "weblinktextlist".
// A list data type does not subclass the data type of its items. It owns an instance of it (this.item) and asks it for
// each item's text and markup, so the item type's methods always handle one item, and the list's handle the list.


/**
 * Returns the items in list cell data, skipping empty entries (null, undefined and empty strings).
 * @param {Array|null|undefined} data - The cell data.
 * @returns {Array} The items, or an empty array if the data is not a list.
 */
function listItems(data) {
    return Array.isArray(data) ? data.filter((item) => item !== null && item !== undefined && item !== "") : [];
}

/**
 * Returns the items in list cell data, with empty entries (null, undefined and empty strings) replaced by a placeholder.
 * @param {Array|null|undefined} data - The cell data.
 * @param {string} placeholder - The text shown for an empty entry.
 * @returns {Array} The items, or an empty array if the data is not a list.
 */
function withPlaceholders(data, placeholder) {
    return Array.isArray(data)
        ? data.map((item) => (item === null || item === undefined || item === "" ? placeholder : item))
        : [];
}

/**
 * Base class for list data types. Cell data is an array of values of the item type. An empty list displays the
 * nullValuePlaceholder. The list's text is the item texts joined with the separator, and is what the list searches,
 * orders and exports by. Subclasses set the static itemClass and the separator, and implement displayValue.
 * @extends DataTypeBase
 */
class ListBase extends DataTypeBase {
    /** The data type class of the items, e.g. Text. Set by subclasses. */
    static itemClass = null;

    /** The separator placed between items, in the cell and in the list's text. */
    separator = ", ";

    /**
     * @param {Object} column - The column specification this data type belongs to.
     * @param {Function|null} [filterClass=null] - The filter class for the column, or null for no filter.
     */
    constructor(column, filterClass = null) {
        super(column, filterClass);
        // The item type reads the same column specification (e.g. max_display_length), but has no filter of its own
        this.item = new this.constructor.itemClass(column);
    }

    /**
     * A list with no items is empty.
     * @param {Array|null|undefined} data - The cell data.
     * @returns {boolean} True if there are no items.
     */
    isEmpty(data) {
        return listItems(data).length === 0;
    }

    /**
     * The item texts joined with the separator.
     * @param {Array|null|undefined} v - The list cell data.
     * @returns {string} The joined texts, or an empty string if there are none.
     */
    plainText(v) {
        return listItems(v).map((item) => this.item.plainText(item)).join(this.separator);
    }

    /**
     * Filter options of list columns are single items (see getOptions in the data sources), so their text is the item's.
     * @param {*} option - One item.
     * @returns {string} The item's plain text.
     */
    optionText(option) {
        return this.item.plainText(option);
    }

    /**
     * The normalised text of each item, used to filter the list item by item.
     * @param {Array|null|undefined} data - The cell data.
     * @returns {string[]} The items' search texts.
     */
    itemSearchTexts(data) {
        return listItems(data).map((item) => this.item.searchText(item));
    }

    /**
     * Searches and orders by the normalised joined item texts, so a search for any item finds the row.
     * @param {Array|null|undefined} data - The cell data.
     * @returns {string} The search value.
     */
    searchValue(data) {
        return this.searchText(data);
    }

    /**
     * Exports the full text of every item joined with the separator, rather than the displayed list, which can be
     * truncated or shortened.
     * @param {Array|null|undefined} cellData - The list cell data.
     * @param {*} rowData - The full row data.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {string} The joined item texts, or an empty string if there are none.
     */
    exportValue(cellData, rowData, tableManagerReference) {
        return this.plainText(cellData);
    }

    /**
     * Makes an element in the cell open the shared list popup, listing every item in full, one per line, below it.
     * Clicking it does not follow a link or reach row click handlers, e.g. row selection.
     * @param {HTMLElement} cell - The rendered table cell.
     * @param {string} selector - Selects the element in the cell that opens the popup.
     * @param {Array} cellData - The list cell data.
     */
    _bindListPopup(cell, selector, cellData, nullPlaceholder = null) {
        const trigger = cell.querySelector(selector);
        if (!trigger) {
            return;
        }
        trigger.addEventListener("click", (e) => {
            e.preventDefault();
            e.stopPropagation();
            const items = nullPlaceholder === null ? listItems(cellData) : withPlaceholders(cellData, nullPlaceholder);
            showListPopup(trigger, items.map((item) => this.item.renderHtml(item, 0)));
        });
    }
}

export { ListBase, listItems, withPlaceholders };


// This class represents the "checkbox" data type used in the table manager.
// This is a specialised data type that renders a checkbox in each cell of the column. 
// It allows users to select or deselect rows by checking or unchecking the checkboxes.


/**
 * Data type for checkbox columns. Each cell renders a checkbox. Checked rows are tracked in the table manager's
 * activeCheckBoxes state, so the selection is kept across pages and filters.
 * @extends DataTypeBase
 */
class Checkbox extends DataTypeBase {
    
    /**
     * Renders the checkbox for a cell. The display type builds an input with the row id and the row's data as data-*
     * attributes. Other types return the row id, for search, ordering and type detection.
     * @param {{row_id: (number|string), data?: Object}|null} data - The cell data for the row.
     * @param {string} type - The DataTables render type: "display", "filter", "sort" or "type".
     * @param {*} row - The full row data (unused).
     * @param {Object} meta - The DataTables cell metadata (unused).
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {string|number} The checkbox HTML for the display type, otherwise the row id, or "" if there is no data.
     */
    dataTableRenderer(data, type, row, meta, tableManagerReference) {
        if (type === "display" && data) {
            const newCheckBox = document.createElement("input");
            newCheckBox.type = "checkbox";
            
            if (data.row_id !== undefined) {
                newCheckBox.id = 'chkbx_' + tableManagerReference.tableId + '_' + data.row_id;
                newCheckBox.setAttribute('data-row_id', data.row_id);
            }

            if (data.data !== undefined) {
                let keys = Object.getOwnPropertyNames(data.data)
                for (const key of keys) {
                    newCheckBox.setAttribute('data-' + key, data.data[key]);
                }
            }

            return newCheckBox.outerHTML;
        }
        // Search, order and type return
        return data ? data.row_id : ""
    }

    /**
     * Attaches the checkbox event handlers to a cell. Handlers come from the column's eventRegister, or from the default
     * click handler if none is set. If any event enables row click, clicking anywhere on the row toggles the checkbox.
     * @param {HTMLElement} cell - The rendered table cell containing the checkbox.
     * @param {{row_id: (number|string), data?: Object}} cellData - The cell data for the row. Nothing is attached if it is empty.
     * @param {*} rowData - The full row data (unused).
     * @param {number} rowIndex - The index of the row (unused).
     * @param {number} colIndex - The index of the column (unused).
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    eventHookup(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference) {
        if (!cellData) {
            return;
        }
        
        // Resolved once per column and kept on the data type, so the column specification is not modified.
        // Use the column's eventRegister if specified, otherwise register and use the default click handler.
        if (!this.eventRegister)
        {
            if (this.column.eventRegister) {
                this.eventRegister = this.column.eventRegister;
            } else {
                tableManagerReference.eventRegistry.registerEventHandler('defaultCheckboxClick', this.defaultClickHandler.bind(this));
                this.eventRegister = {
                    'click': {
                        handler: 'defaultCheckboxClick',
                        enableRowClick: true
                    }
                };
            }
        }

        const checkbox = cell.querySelector('input[type="checkbox"]');
        let anyRowClick = false;

        for (const event of Object.getOwnPropertyNames(this.eventRegister)) {
            const handlerName = this.eventRegister[event].handler;
            const handlerFunction = tableManagerReference.eventRegistry.getEventHandler(handlerName);
            
            if (handlerFunction == undefined) {
                console.error(`Handler function ${handlerName} not found in event registry.`);
                continue;
            }

            const listener = (e) => handlerFunction(e, cellData, tableManagerReference);
            checkbox?.addEventListener(event, listener);

            if (this.eventRegister[event].enableRowClick) {
                anyRowClick = true;
            }
        }

        // Add a single listener to the parent row if any event enables row click, so that clicking anywhere
        // on the row toggles the checkbox. Registered once regardless of how many events enable it.
        if (anyRowClick && checkbox) {
            cell.parentElement?.addEventListener("click", (e) => {
                // Ignore clicks on (or inside) interactive elements: links keep their navigation,
                // and the checkbox itself must not be toggled twice.
                if (e.target.closest("a, input, button, select, label")) {
                    return;
                }
                checkbox.click();
            });
        }
    }

    /**
     * Default click handler. Adds the row to, or removes it from, the active checkboxes state, then publishes a
     * checkboxStateChanged event. In single-select mode (checkboxMultiSelect: false) checking a row first clears any
     * other selection.
     * @param {Event} e - The click event. Its target is the checkbox.
     * @param {{row_id: (number|string), data?: Object}} cellData - The cell data for the row.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    defaultClickHandler(e, cellData, tableManagerReference) {
        const checkbox = e.target;
        const rowId = Number.parseInt(cellData.row_id);

        if (checkbox.checked) {
            if (this.column.checkboxMultiSelect === false) {
                this.clearOtherSelections(checkbox, rowId, tableManagerReference);
            }
            tableManagerReference.state.activeCheckBoxes.set(rowId, cellData);
        } else {
            tableManagerReference.state.activeCheckBoxes.delete(rowId);
        }

        tableManagerReference.eventPubSub.publish('checkboxStateChanged', { rowId: rowId, checked: checkbox.checked, cellData: cellData });
    }

    /**
     * Single-select helper. Removes every other row from the active checkboxes state, publishes an unchecked
     * checkboxStateChanged event for each one, and unchecks their rendered checkboxes.
     * @param {HTMLInputElement} checkbox - The checkbox that was just checked. It is left alone.
     * @param {number} rowId - The row id of the checkbox that was just checked.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    clearOtherSelections(checkbox, rowId, tableManagerReference) {
        const activeCheckboxes = tableManagerReference.state.activeCheckBoxes;

        for (const [activeRowId, activeCellData] of [...activeCheckboxes]) {
            if (activeRowId === rowId) {
                continue;
            }
            activeCheckboxes.delete(activeRowId);
            tableManagerReference.eventPubSub.publish('checkboxStateChanged', { rowId: activeRowId, checked: false, cellData: activeCellData });
        }

        // Rendered rows on the current page; rows on other pages are unchecked by synchroniseVisibleCheckState when drawn
        checkbox.closest("tbody")?.querySelectorAll('input[type="checkbox"]').forEach((rowCheckbox) => {
            if (rowCheckbox !== checkbox) {
                rowCheckbox.checked = false;
            }
        });
    }

    /**
     * Syncs the checked state of the checkboxes in the rendered rows with the active checkboxes state. Does nothing
     * if the table has no checkbox column.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    static synchroniseVisibleCheckState(tableManagerReference) {
        const checkboxCol = tableManagerReference.columns.find((col) => col.data_type === "checkbox");
        if (!checkboxCol) {
            return;
        }

        // Sync the check state of the checkboxes in the rendered rows with the activeCheckBoxes state
        const activeCheckboxes = tableManagerReference.state.activeCheckBoxes;
        tableManagerReference.dataTableReference.cells(null, checkboxCol.col_idx, { search: "applied" }).nodes().each((cell) => {
            const rowCheckbox = cell.querySelector('input[type="checkbox"]');
            if (rowCheckbox) {
                rowCheckbox.checked = activeCheckboxes.has(Number.parseInt(rowCheckbox.dataset.row_id));
            }
        });
    }
}

/**
 * The header checkbox for a checkbox column. Clicking it selects or deselects every row matching the current search
 * and filters, across all pages. Its state shows whether those rows are all, some or none selected.
 */
class MasterCheckbox{

    column;
    tableManagerReference;
    checkboxElement;
    pending = null; // Promise for the in-flight search-set request
    searchSetValid = true; // False while an update is pending or if the last one failed
    abortController = null; // Cancels a superseded request
    
    /**
     * @param {Object} checkboxColumnColumnReference - The checkbox column specification.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    constructor(checkboxColumnColumnReference, tableManagerReference) {        
        this.column = checkboxColumnColumnReference;
        this.tableManagerReference = tableManagerReference;
    }

    /**
     * Creates the master checkbox input and connects its change event to clickHandler. In single-select mode
     * (checkboxMultiSelect: false) the master checkbox is disabled, so it does nothing.
     * @returns {HTMLInputElement} The master checkbox element.
     */
    createHtmlElement() {
        const checkbox = document.createElement("input");
        checkbox.type = "checkbox";
        checkbox.disabled = this.column.checkboxMultiSelect === false;
        checkbox.addEventListener("change", (e) => this.clickHandler(e, this.tableManagerReference));
        this.checkboxElement = checkbox;
        return checkbox;
    }

    /**
     * Handles a change to the master checkbox. Waits for any in-flight search-set request, then selects or deselects
     * every row in the search set. If the search set could not be loaded, the click is ignored and the checkbox is
     * reverted to match the active state.
     * @async
     * @param {Event} event - The change event. Its target is the master checkbox.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {Promise<void>}
     */
    async clickHandler(event, tableManagerReference) {
        const masterCheckbox = event.target;
        const activeCheckboxes = tableManagerReference.state.activeCheckBoxes;

        // Wait for any in-flight search-set request (never rejects). Loop in case a newer search
        // superseded the request we were waiting on.
        let awaited;
        do {
            awaited = this.pending;
            await awaited;
        } while (awaited !== this.pending);

        // The search set is stale if the last update failed, so don't act on the click
        if (!this.searchSetValid) {
            console.error("Master checkbox click ignored: the search set could not be updated from the server.");
            this.synchroniseCheckedState(); // Revert the checkbox to reflect the real state
            return;
        }

        // Cell data for every row matching the current search/filters, regardless of pagination
        let searchSetCheckboxes = tableManagerReference.state.currentSearchCheckBoxes;

        this.applyMasterCheckClick(masterCheckbox, activeCheckboxes, searchSetCheckboxes, tableManagerReference);
    }

    /**
     * Adds or removes every row in the search set from the active checkboxes, depending on the master checkbox state.
     * A click from the indeterminate state always selects all rows. Rendered rows on the current page are updated to match.
     * @param {HTMLInputElement} masterCheckboxElement - The master checkbox element.
     * @param {Map<number, Object>} activeCheckboxes - The active checkboxes, keyed by row id.
     * @param {Map<number, Object>} searchSetCheckboxes - Checkbox data for every row matching the current search, keyed by row id.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    applyMasterCheckClick(masterCheckboxElement, activeCheckboxes, searchSetCheckboxes, tableManagerReference) {        
        const wasIndeterminate = masterCheckboxElement.indeterminate;       

        let isChecked;
        // If transitioning from indeterminate, force checked state and add all rows
        if (wasIndeterminate) {
            isChecked = true;
            masterCheckboxElement.checked = true;
            masterCheckboxElement.indeterminate = false;

            searchSetCheckboxes.forEach((checkBox, row_id) =>  {
                activeCheckboxes.set(row_id, checkBox);
            });
        } else {
            // Normal toggle: checked = add all, unchecked = remove all
            isChecked = masterCheckboxElement.checked;
            searchSetCheckboxes.forEach( (checkBox, row_id) =>  {
                isChecked ? activeCheckboxes.set(row_id, checkBox) : activeCheckboxes.delete(row_id);                
            });
        }

        // Sync only the rows currently rendered in the DOM
        tableManagerReference.dataTableReference.cells(null, this.column.col_idx, { page: "current", search: "applied" }).nodes().each((cell) => {
        const rowCheckbox = cell.querySelector('input[type="checkbox"]');
        if (rowCheckbox) {
            rowCheckbox.checked = isChecked;
        }
        });

        // A single event for the whole search set, so subscribers that read the activeCheckBoxes state stay in step
        tableManagerReference.eventPubSub.publish('checkboxStateChanged', { master: true, checked: isChecked });
    }

    /**
     * Reloads the search set for the current search and filters, then updates the master checkbox to match.
     * @async
     * @returns {Promise<void>}
     */
    async updateCheckBoxSearchSet() {
        // Update the currentSearchCheckBoxes map with the checkbox data for all rows matching the current search/filters, regardless of pagination
        await this.populateCurrentSearchCheckBoxes();

        this.synchroniseCheckedState();
    }

    /**
     * Loads the checkbox data for every row matching the current search and filters from the data source, and stores it
     * in state.currentSearchCheckBoxes keyed by row id. A newer call aborts any request still in flight. On failure the
     * error is logged and the previous search set is kept. Never rejects.
     * @async
     * @returns {Promise<void>} Resolves once the search set has been updated.
     */
    async populateCurrentSearchCheckBoxes() {
        // A newer search supersedes any request still in flight, so a stale response can never overwrite fresh state
        this.abortController?.abort();
        const controller = new AbortController();
        this.abortController = controller;

        // Stored as a promise so anything needing the search set (e.g. the master checkbox click) can await it.
        // It never rejects: failures are logged and the previous search set is kept.
        this.searchSetValid = false;
        const request = (async () => {
            try {
                const checkBoxData = await this.tableManagerReference.dataSource.getSearchSetRows(this.column, controller.signal);
                if (controller.signal.aborted) {
                    return;
                }

                this.tableManagerReference.state.currentSearchCheckBoxes.clear();

                for (const checkbox of checkBoxData) {
                    if (checkbox?.row_id != null) {
                        const rowId = Number.parseInt(checkbox.row_id);
                        this.tableManagerReference.state.currentSearchCheckBoxes.set(rowId, checkbox);
                    }
                }
                this.searchSetValid = true;
            } catch (error) {
                if (error.name !== "AbortError") {
                    console.error("Failed to get checkbox data for the current search set:", error);
                }
            }
        })();

        this.pending = request;
        await request;
    }

    /**
     * Sets the master checkbox to checked, unchecked or indeterminate, depending on how many rows in the current
     * search set are active. Checked means every row in the search set is active, unchecked means none is, and
     * anything in between is indeterminate. While nothing is active the checkbox is always unchecked.
     */
    synchroniseCheckedState() {
        const activeCheckboxes = this.tableManagerReference.state.activeCheckBoxes;
        const searchRowIds = [...this.tableManagerReference.state.currentSearchCheckBoxes.keys()];

        const allChecked = activeCheckboxes.size > 0 && searchRowIds.every((rowId) => activeCheckboxes.has(rowId));
        const noneChecked = !searchRowIds.some((rowId) => activeCheckboxes.has(rowId));

        this.checkboxElement.indeterminate = !allChecked && !noneChecked;
        this.checkboxElement.checked = allChecked;
    }
}

export { Checkbox, MasterCheckbox };


// Popups shared by the data types and filters.

// Popups close when the user clicks anywhere else. One document listener serves every popup, and popups that have been
// removed from the page (e.g. a destroyed table) are dropped from the set as they are found.
const closeOnOutsideClick = new Map(); // popup -> opener element (or null) that does not count as an outside click
let outsideClickListenerAdded = false;

/**
 * Registers a popup to be closed by the next click anywhere on the document. The document listener is added once, on
 * first use. Used by the filter symbol popups and the list popup.
 * @param {HTMLElement} popup - The popup element.
 * @param {HTMLElement} [opener] - The element that toggles the popup. Clicks on it do not dismiss the popup here, so its
 * own click handler can see the current state and toggle.
 */
function registerPopupForOutsideClick(popup, opener = null) {
    if (!outsideClickListenerAdded) {
        outsideClickListenerAdded = true;
        document.addEventListener("click", (e) => {
            for (const [p, opener] of closeOnOutsideClick) {
                if (!p.isConnected) {
                    closeOnOutsideClick.delete(p);
                } else if (!(opener && opener.contains(e.target))) {
                    p.classList.remove("tm-open");
                }
            }
        }, true);
    }
    closeOnOutsideClick.set(popup, opener);
}

// The list popup is attached to the document body rather than the cell, so the scroll body of a scrollX table does not
// clip it. One popup is shared by every list cell, as only one can be open at a time. It closes on the next click
// anywhere (via the shared outside-click listener) or when anything scrolls.
let listPopup = null;

/**
 * Returns the shared list popup, creating it and its close listeners on first use.
 * @returns {HTMLDivElement} The popup element.
 */
function getListPopup() {
    if (listPopup === null) {
        listPopup = document.createElement("div");
        listPopup.classList.add("tm-link-list-popup");
        document.body.appendChild(listPopup);
        registerPopupForOutsideClick(listPopup);
        window.addEventListener("scroll", (e) => {
            // Scrolling a long list inside the popup itself keeps it open
            if (!listPopup.contains(e.target)) {
                listPopup.classList.remove("tm-open");
            }
        }, true);
    }
    return listPopup;
}

/**
 * Fills the shared list popup with one line per item and opens it below an element.
 * @param {HTMLElement} anchorElement - The element the popup is placed below, e.g. the icon that was clicked.
 * @param {string[]} itemsHtml - The markup of each line.
 */
function showListPopup(anchorElement, itemsHtml) {
    const popup = getListPopup();
    popup.replaceChildren();
    for (const html of itemsHtml) {
        const line = document.createElement("div");
        line.classList.add("tm-link-list-popup-item");
        line.innerHTML = html;
        popup.appendChild(line);
    }

    const rect = anchorElement.getBoundingClientRect();
    popup.style.left = (rect.left + window.scrollX) + "px";
    popup.style.top = (rect.bottom + window.scrollY) + "px";
    popup.classList.add("tm-open");
}

export { registerPopupForOutsideClick, showListPopup };


// This class represents the "text" data type used in the table manager.
// It displays text, truncated to the column's max_display_length. Its filter is chosen in the data type factory.


/**
 * Data type for text columns. Displays text, truncated to max_display_length when set. Also the base class for the
 * other text-based data types.
 * @extends DataTypeBase
 */
class Text extends DataTypeBase {

    /**
     * Displays the text's markup, truncated to max_display_length (see renderHtml). Numbers and booleans are shown as
     * they are.
     * @param {*} data - The cell text, or a formatted value.
     * @returns {*} The display markup.
     */
    displayValue(data) {
        return this._isText(data) ? this.renderHtml(data, this.column.max_display_length) : data;
    }

    /**
     * The markup displaying a value: its markup (see displayHtml) truncated with an ellipsis if it is longer than
     * maxDisplayLength, then wrapped by _wrapDisplay. Truncated text is followed by an icon that shows the full text
     * for a few seconds (the full text is also kept in the title attribute). Used for the cell, and by the list data
     * types for each item.
     * @param {*} value - The value: a string, a formatted value, or for subclasses e.g. a link object.
     * @param {number|undefined} maxDisplayLength - The maximum number of displayed characters, or a falsy value for no limit.
     * @param {boolean} [expandIcon=true] - Whether truncated text gets its expand icon.
     * @returns {string} The markup.
     */
    renderHtml(value, maxDisplayLength, expandIcon = true) {
        const html = truncateHtml(this.displayHtml(value), maxDisplayLength, expandIcon, this.column.breakStyle).content;
        return this._wrapDisplay(value, html);
    }

    /**
     * Wraps a value's (possibly truncated) display markup, e.g. in a link. The default returns the markup unchanged.
     * @param {*} value - The value.
     * @param {string} html - The display markup.
     * @returns {string} The wrapped markup.
     */
    _wrapDisplay(value, html) {
        return html;
    }

    /**
     * Searches and orders by the normalised plain text (see searchText), so e.g. "PIP₃" and "PIP3" are treated the
     * same. Numbers and booleans are returned as they are, keeping their type.
     * @param {*} data - The cell data.
     * @returns {*} The search value.
     */
    searchValue(data) {
        return this._isText(data) ? this.searchText(data) : data;
    }

    /**
     * Whether a cell value is text: a string, or an object such as a formatted value, link or list.
     * @param {*} data - The cell data.
     * @returns {boolean} True for text values.
     */
    _isText(data) {
        return typeof data === "string" || (data !== null && typeof data === "object");
    }

    /**
     * Hooks up the expand icons of truncated text in the cell.
     * @param {HTMLElement} cell - The rendered table cell.
     * @param {*} cellData - The cell data.
     * @param {*} rowData - The full row data.
     * @param {number} rowIndex - The index of the row.
     * @param {number} colIndex - The index of the column.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    eventHookup(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference) {
        bindTruncationToggles(cell);
    }

    //------------------------------------------------------------------------------//
    //  Cell value helpers. Subclasses with other data shapes (e.g. links) override  //
    //  plainText and displayHtml; everything that needs text, search text or       //
    //  markup goes through these rather than reading the data directly.            //
    //------------------------------------------------------------------------------//

    /**
     * The text of a cell value as the user reads it: a formatted value's content, or a string with any markup removed
     * and entities decoded (e.g. "&alpha;" to "α"). Used for exports, option labels and truncation lengths.
     * @param {*} v - The cell value: a string, a {content, formatting} object, or another primitive.
     * @returns {string} The plain text, or an empty string if the value is null or undefined.
     */
    plainText(v) {
        if (v === null || v === undefined) {
            return "";
        }
        if (typeof v === "object") {
            // Formatted values hold plain text, with the formatting kept separately
            return v.content === null || v.content === undefined ? "" : String(v.content);
        }
        return htmlToText(String(v));
    }

    /**
     * The markup to display for a cell value, before truncation. Formatted values get their format tags with the text
     * escaped. Strings are server-built and may hold markup, so they are used as given.
     * @param {string|{content: string, formatting?: Array}} v - The cell value.
     * @returns {string} The markup.
     */
    displayHtml(v) {
        if (v !== null && typeof v === "object") {
            return applyFormatTags(v.content, v.formatting);
        }
        return String(v);
    }
}

export { Text };


// This class represents the "numeric" data type used in the table manager.
// It displays numbers rounded to the column's precision. Its filter (a numeric range) is chosen in the data type factory.


/**
 * Data type for numeric columns. Displays values rounded to the column's precision.
 * @extends DataTypeBase
 */
class Numeric extends DataTypeBase {

    /**
     * Formats a value for display to the column's precision, when one is set. Non-numeric values are shown unchanged.
     * Search and ordering use the raw values (DataTypeBase's searchValue and sortValue).
     * @param {*} data - The cell data.
     * @returns {*} The display value.
     */
    displayValue(data) {
        // Show non-numeric values (e.g. empty strings or placeholder text from older cached responses) unchanged rather than as "NaN"
        const numericValue = parseFloat(data);
        if (!Number.isFinite(numericValue)) {
            return data;
        }
        const precision = this.column.precision;
        if (precision !== undefined && !isNaN(precision)) {
            return numericValue.toFixed(precision);
        }
        return data;
    }

    /**
     * Exports a numeric value as a number, rounded to the column's precision when one is set, so Excel can sort and
     * calculate on it. Non-numeric values are exported as plain text.
     * @param {*} cellData - The cell data.
     * @param {*} rowData - The full row data.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {number|string} The number to export, or the plain text of a non-numeric value, or "" if empty.
     */
    exportValue(cellData, rowData, tableManagerReference) {
        if (this.isEmpty(cellData)) {
            return "";
        }
        const numericValue = Number.parseFloat(cellData);
        if (!Number.isFinite(numericValue)) {
            return this.plainText(cellData);
        }
        const precision = this.column.precision;
        return precision !== undefined && !isNaN(precision) ? Number(numericValue.toFixed(precision)) : numericValue;
    }
}

export { Numeric };


// This class represents the "referencelist" data type used in the table manager.
// The cell shows the number of references as a link, which opens a modal listing the full citations. The data for this
// data type is expected to be an array of reference objects in the format
// {authors, year, title, journal, reference, web_link_index, href}, where web_link_index is a PubMed ID or a DOI and
// href links to it (null when neither applies).
// Ordering uses the number of references; search and export use the reference identifiers joined together.


const IDENTIFIER_SEPARATOR = "; ";

// The modal is a native <dialog> attached to the document body, shared by every reference list cell as only one can be
// open at a time. showModal() gives it a backdrop, closes it on Escape and keeps focus inside it.
let referenceModal = null;

/**
 * Returns the shared reference modal, creating it and its close handlers on first use.
 * @returns {HTMLDialogElement} The modal element.
 */
function getReferenceModal() {
    if (referenceModal === null) {
        referenceModal = document.createElement("dialog");
        referenceModal.classList.add("tm-reference-modal");

        const header = document.createElement("div");
        header.classList.add("tm-reference-modal-header");
        const title = document.createElement("h4");
        title.classList.add("tm-reference-modal-title");
        const closeButton = document.createElement("button");
        closeButton.setAttribute("type", "button");
        closeButton.setAttribute("aria-label", "Close");
        closeButton.classList.add("tm-reference-modal-close");
        closeButton.innerHTML = "&times;";
        closeButton.addEventListener("click", () => referenceModal.close());
        header.append(title, closeButton);

        const body = document.createElement("div");
        body.classList.add("tm-reference-modal-body");

        referenceModal.append(header, body);
        // A click on the backdrop targets the dialog itself, while clicks on its content target the children
        referenceModal.addEventListener("click", (e) => {
            if (e.target === referenceModal) {
                referenceModal.close();
            }
        });
        document.body.appendChild(referenceModal);
    }
    return referenceModal;
}

/**
 * Data type for columns holding a list of literature references. Cell data is an array of reference objects. The cell
 * shows the number of references as a link that opens a modal with the full citations, ordered as supplied. No filter
 * control is built. Extends DataTypeBase.
 * @extends DataTypeBase
 */
class ReferenceList extends DataTypeBase {

    /**
     * A list with no references is empty, so it displays the nullValuePlaceholder.
     * @param {Array<Object>|null|undefined} data - The cell data.
     * @returns {boolean} True if there are no references.
     */
    isEmpty(data) {
        return listItems(data).length === 0;
    }

    /**
     * Displays the number of references as a "N refs" link (see eventHookup).
     * @param {Array<Object>} data - The cell data.
     * @returns {string} The link markup.
     */
    displayValue(data) {
        const count = listItems(data).length;
        const link = document.createElement("a");
        link.setAttribute("href", "#");
        link.classList.add("tm-reference-list-link");
        link.textContent = `${count} ${count === 1 ? "ref" : "refs"}`;
        return link.outerHTML;
    }

    /**
     * Searches the reference identifiers joined, so searching for a PMID or DOI finds the row.
     * @param {Array<Object>|null|undefined} data - The cell data.
     * @returns {string} The identifiers joined.
     */
    searchValue(data) {
        return this._identifiers(data);
    }

    /**
     * Orders by the number of references.
     * @param {Array<Object>|null|undefined} data - The cell data.
     * @returns {number} The number of references.
     */
    sortValue(data) {
        return listItems(data).length;
    }

    /**
     * Opens the reference modal when the cell's "N refs" link is clicked.
     * @param {HTMLElement} cell - The rendered table cell.
     * @param {*} cellData - The cell data.
     * @param {*} rowData - The full row data.
     * @param {number} rowIndex - The index of the row.
     * @param {number} colIndex - The index of the column.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    eventHookup(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference) {
        const link = cell.querySelector(".tm-reference-list-link");
        if (!link) {
            return;
        }

        link.addEventListener("click", (e) => {
            e.preventDefault();
            // Stops the click from reaching row click handlers, e.g. row selection
            e.stopPropagation();

            const modal = getReferenceModal();
            modal.querySelector(".tm-reference-modal-title").textContent = this.column.title || "References";
            modal.querySelector(".tm-reference-modal-body")
                .replaceChildren(...listItems(cellData).map((reference) => this._citation(reference)));
            modal.showModal();
            modal.querySelector(".tm-reference-modal-body").scrollTop = 0;
        });
    }

    /**
     * Exports the reference identifiers joined, rather than the "N refs" link text.
     * @param {Array<Object>|null|undefined} cellData - The cell data.
     * @param {*} rowData - The full row data.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {string} The reference identifiers joined.
     */
    exportValue(cellData, rowData, tableManagerReference) {
        return this._identifiers(cellData);
    }

    /**
     * Builds the citation element for one reference, in the format used by the legacy endogenous ligands page:
     * "Authors. (Year)", the title, then "Journal, Reference [PMID: id]" with the identifier linked.
     * @param {{authors?: string, year?: number, title?: string, journal?: string, reference?: string,
     *          web_link_index?: string, href?: string|null}} reference - The reference.
     * @returns {HTMLDivElement} The citation element.
     */
    _citation(reference) {
        const citation = document.createElement("div");
        citation.classList.add("tm-reference");

        const heading = document.createElement("b");
        heading.textContent = `${reference.authors ?? ""}. (${reference.year ?? ""})`;
        const title = document.createElement("div");
        title.textContent = reference.title ? `${reference.title}.` : "";

        const source = document.createElement("div");
        const journal = document.createElement("i");
        journal.textContent = reference.journal ?? "";
        const volume = document.createElement("b");
        volume.textContent = reference.reference ?? "";
        source.append(journal, ", ", volume);

        const index = reference.web_link_index;
        if (index) {
            const identifier = reference.href ? document.createElement("a") : document.createElement("span");
            if (reference.href) {
                identifier.setAttribute("href", reference.href);
                identifier.setAttribute("target", "_blank");
            }
            identifier.textContent = index;
            source.append(` [${this._identifierLabel(index)}: `, identifier, "]");
        }

        citation.append(heading, title, source);
        return citation;
    }

    /**
     * Returns the label for a reference identifier: "PMID" for a PubMed ID, "DOI" for a DOI.
     * @param {string} index - The reference identifier.
     * @returns {string} The label.
     */
    _identifierLabel(index) {
        return /^\d+$/.test(index) ? "PMID" : index.startsWith("10.") ? "DOI" : "ID";
    }

    /**
     * Returns the reference identifiers joined, skipping references without one.
     * @param {Array<Object>|null|undefined} data - The cell data.
     * @returns {string} The identifiers joined, or an empty string if there are none.
     */
    _identifiers(data) {
        return listItems(data).map((reference) => reference.web_link_index).filter((index) => index).join(IDENTIFIER_SEPARATOR);
    }
}

export { ReferenceList };


// This class represents the "textlist" data type used in the table manager.
// It renders a list of text items in one cell. The data for this data type is expected to be an array of items, each a
// string or a {content, formatting} object as used by "text".
// The items are joined with a separator and the joined text is truncated as one piece, to the column's
// max_display_length. The optional max_list_items column property limits how many items the cell shows; a "more" icon
// then opens the popup listing every item. The expand icon of the truncated text is controlled by the extendMode column property:
//   "popover" (default) - a popup listing the full list, one item per line, as the "weblinktextlist" data type does.
//   "extend"            - the remaining text is shown in the cell for a few seconds, as for truncated text.


/**
 * Data type for columns holding a list of text items. Cell data is an array of Text cell values. The cell shows the
 * items separated by "; ", truncated as a whole (see truncateHtml).
 * @extends ListBase
 */
class TextList extends ListBase {
    static itemClass = Text;
    separator = "; ";

    /**
     * Displays the item markup joined with the separator, truncated as one piece to max_display_length.
     * @param {Array} data - The cell data.
     * @returns {string} The display markup.
     */
    displayValue(data, tableManagerReference) {
        const items = withPlaceholders(data, tableManagerReference.nullValuePlaceholder);
        const maxItems = this.column.max_list_items;
        const visible = maxItems ? items.slice(0, maxItems) : items;
        const html = visible.map((item) => this.item.displayHtml(item)).join(this.separator);
        if (visible.length === items.length) {
            return truncateHtml(html, this.column.max_display_length, true, this.column.breakStyle).content;
        }

        // Hidden items get one "more" icon (opening the popup), so the truncated text gets no icon of its own
        const truncated = truncateHtml(html, this.column.max_display_length, false, this.column.breakStyle).content;
        const moreLink = document.createElement("a");
        moreLink.setAttribute("href", "#");
        moreLink.classList.add("tm-link-list-more");
        moreLink.innerHTML = "<img width='12px' title='Show more' height='12px' src='/static/home/images/plus_grey.png'>";

        // Kept on one line, so the "more" icon is always beside the last visible item
        const noWrapSpan = document.createElement("span");
        noWrapSpan.classList.add("tm-link-list-no-wrap");
        noWrapSpan.innerHTML = truncated + this.separator + moreLink.outerHTML;
        noWrapSpan.style.whiteSpace = "nowrap";
        return noWrapSpan.outerHTML;
    }

    /**
     * Hooks up the expand icon of the truncated list. In "extend" mode it shows the remaining text in the cell (the Text
     * behaviour). In "popover" mode it opens the shared popup listing every item.
     * @param {HTMLElement} cell - The rendered table cell.
     * @param {*} cellData - The cell data.
     * @param {*} rowData - The full row data.
     * @param {number} rowIndex - The index of the row.
     * @param {number} colIndex - The index of the column.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    eventHookup(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference) {
        const placeholder = tableManagerReference.nullValuePlaceholder;
        if (cell.querySelector(".tm-link-list-more")) {
            this._bindListPopup(cell, ".tm-link-list-more", cellData, placeholder);
        } else if (this.column.extendMode === "extend") {
            bindTruncationToggles(cell);
        } else {
            this._bindListPopup(cell, ".tm-text-expand", cellData, placeholder);
        }
    }
}

export { TextList };


// Text and markup helpers shared by the text-based data types and the filters. They hold no state, so they are plain
// functions rather than data type methods.

// How long the full text stays shown after its expand icon is clicked
const EXPAND_DURATION_MS = 5000;

/**
 * Normalises text for searching and filtering. NFKC folds compatibility characters onto their plain forms (e.g. "PIP₃"
 * to "PIP3", the micro sign to Greek mu), so typed text, chosen options and cell data compare equal. Must match the
 * server, which applies the same form to filter values and database columns (TextFilter and the `nfkc` lookup).
 * @param {*} text - The text to normalise.
 * @returns {string} The normalised text.
 */
function normalizeForSearch(text) {
    return String(text).normalize("NFKC");
}

/**
 * Escapes the characters that are special in HTML text, so plain text can be inserted as markup.
 * @param {string} text - The plain text.
 * @returns {string} The escaped text.
 */
function escapeHtml(text) {
    return text.replace(/&/g, "&amp;").replace(/</g, "&lt;").replace(/>/g, "&gt;");
}

/**
 * Parses HTML into an inert fragment (nothing is loaded or run), with entities decoded into text.
 * @param {string} html - The HTML (or plain text).
 * @returns {DocumentFragment} The parsed content.
 */
function parseHtml(html) {
    const template = document.createElement("template");
    template.innerHTML = String(html);
    return template.content;
}

/**
 * Converts markup to the text it displays: tags removed and entities decoded. Text without "<" or "&" is returned
 * as it is, as parsing every cell would be slow.
 * @param {string} html - The markup (or plain text).
 * @returns {string} The displayed text.
 */
function htmlToText(html) {
    return /[<&]/.test(html) ? parseHtml(html).textContent : html;
}

/**
 * Truncates markup to maxDisplayLength displayed characters with an ellipsis. Truncated text is returned as a span that
 * keeps both versions in its data-full and data-truncated attributes (the full text is also its title), followed by an
 * expand icon that shows the full text in the cell for a few seconds (see bindTruncationToggles).
 * The text may contain HTML tags and entities. The limit applies to the characters as displayed (entities count as
 * one character, tags as none), and the cut never falls inside a tag or entity. An element whose text would be cut
 * (e.g. a sub/superscript) is removed whole rather than shortened; plain text is cut as normal.
 * @param {string} html - The text, optionally containing HTML.
 * @param {number|undefined} maxDisplayLength - The maximum number of displayed characters to show, or a falsy value for no limit.
 * @param {boolean} [expandIcon=true] - Whether to add the expand icon after truncated text.
 * @param {string} [breakStyle="natural"] - How the expanded text wraps: "natural" breaks at word boundaries, "force"
 * breaks anywhere (for long strings without spaces, e.g. SMILES or sequences). Other values count as "natural".
 * @returns {{truncated: boolean, content: string}} Whether the text was truncated, and the text or the span's markup.
 */
function truncateHtml(html, maxDisplayLength, expandIcon = true, breakStyle = "natural") {
    // The displayed length never exceeds the raw length, so short text can skip parsing
    if (!maxDisplayLength || html.length <= maxDisplayLength) {
        return { truncated: false, content: html };
    }

    const fragment = parseHtml(html);
    if (fragment.textContent.length <= maxDisplayLength) {
        return { truncated: false, content: html };
    }

    const fullContainer = document.createElement("div");
    fullContainer.append(fragment.cloneNode(true));
    const fullHtml = fullContainer.innerHTML;

    trimToDisplayLength(fragment, maxDisplayLength);
    const trimmedContainer = document.createElement("div");
    trimmedContainer.append(fragment);
    const truncatedHtml = trimmedContainer.innerHTML + "...";

    const span = document.createElement("span");
    span.classList.add("tm-truncated");
    if (breakStyle === "force") {
        span.classList.add("tm-break-force");
    }
    span.setAttribute("title", fullContainer.textContent);
    span.setAttribute("data-full", fullHtml);
    span.setAttribute("data-truncated", truncatedHtml);

    const text = document.createElement("span");
    text.classList.add("tm-truncated-text");
    text.innerHTML = truncatedHtml;
    span.append(text, " ");

    if (expandIcon) {
        // A span rather than an anchor, as the icon can sit inside a web link
        const icon = document.createElement("span");
        icon.classList.add("tm-text-expand");
        icon.innerHTML = "<img width='12px' title='Show full text' height='12px' src='/static/home/images/plus_grey.png'>";
        span.append(icon);
    }
    return { truncated: true, content: span.outerHTML };
}

/**
 * Cuts a parsed fragment in place so no more than maxLength characters of text remain. Text nodes are cut at the
 * limit. An element that fits is kept whole, and one that would straddle the limit is removed whole. Everything
 * after the cut is removed. Assumes elements are short and contain only text (e.g. sub/superscripts), so only the
 * fragment's top-level nodes are examined.
 * @param {DocumentFragment} fragment - The parsed content to trim.
 * @param {number} maxLength - The maximum number of displayed characters to keep.
 */
function trimToDisplayLength(fragment, maxLength) {
    let remaining = maxLength;
    for (const node of Array.from(fragment.childNodes)) {
        const length = node.textContent.length;
        if (remaining <= 0) {
            node.remove();
        } else if (node.nodeType === Node.TEXT_NODE && length > remaining) {
            // Do not split a surrogate pair (multibyte character) in half,
            // which would show as a replacement character. The first half of a pair is in the range D800-DBFF.
            const end = /[\uD800-\uDBFF]/.test(node.data.charAt(remaining - 1)) ? remaining - 1 : remaining;
            node.data = node.data.slice(0, end);
            remaining = 0;
        } else if (node.nodeType !== Node.TEXT_NODE && node.nodeType !== Node.ELEMENT_NODE) {
            node.remove(); // Comments and the like
        } else if (length > remaining) {
            node.remove();
            remaining = 0;
        } else {
            remaining -= length;
        }
    }
}

/**
 * Makes the expand icons of the truncated text under an element show the full text. The full text is shown in
 * place of the truncated text for EXPAND_DURATION_MS, then the truncated text returns. Clicking the icon does not
 * follow a surrounding link or reach row click handlers.
 * @param {HTMLElement} root - The element containing the truncated text spans.
 */
function bindTruncationToggles(root) {
    for (const truncated of root.querySelectorAll(".tm-truncated")) {
        const icon = truncated.querySelector(".tm-text-expand");
        if (!icon) {
            continue;
        }
        const text = truncated.querySelector(".tm-truncated-text");
        let timer = null;

        // Stops a surrounding link taking focus (and its focus outline) when the icon is pressed
        icon.addEventListener("mousedown", (e) => e.preventDefault());

        icon.addEventListener("click", (e) => {
            e.preventDefault();
            e.stopPropagation();
            text.innerHTML = truncated.dataset.full;
            truncated.classList.add("tm-expanded");
            text.classList.add("tm-truncated-text-expanded");
            clearTimeout(timer);
            timer = setTimeout(() => {
                text.innerHTML = truncated.dataset.truncated;
                truncated.classList.remove("tm-expanded");
                text.classList.remove("tm-truncated-text-expanded");
            }, EXPAND_DURATION_MS);
        });
    }
}

/**
 * Rebuilds HTML from plain text and the format ranges made by the server's HTMLRemover.HTMLtoFormatTags. Ranges
 * are 0-indexed with an exclusive end and all refer to the plain text, so no offsets need adjusting as tags are
 * added. The text is cut at every range boundary and walked left to right. Tags are kept open across segments
 * where they continue, so nested and overlapping ranges come out as correctly nested HTML.
 * @param {string|null|undefined} value - The plain text.
 * @param {string|Array<{start: number, end: number, type: string}>|null|undefined} format - The ranges, as a JSON
 * string or an array. Unknown types and ranges that are empty or fall outside the text are ignored.
 * @returns {string} The text as HTML, with its special characters escaped.
 */
function applyFormatTags(value, format) {
    const text = value === null || value === undefined ? "" : String(value);
    const tagNames = { italics: "i", bold: "b", superscript: "sup", subscript: "sub" };

    let parsed = format;
    if (typeof format === "string") {
        try {
            parsed = JSON.parse(format);
        } catch (e) {
            parsed = [];
        }
    }
    // Outer ranges first: start ascending, then end descending
    const ranges = (Array.isArray(parsed) ? parsed : [])
        .filter((r) => r && tagNames[r.type] && r.start >= 0 && r.end <= text.length && r.end > r.start)
        .sort((a, b) => a.start - b.start || b.end - a.end);
    if (ranges.length === 0) {
        return escapeHtml(text);
    }

    const bounds = [...new Set([0, text.length, ...ranges.flatMap((r) => [r.start, r.end])])].sort((a, b) => a - b);

    let html = "";
    let open = []; // ranges whose tags are currently open, outermost first
    for (let i = 0; i < bounds.length - 1; i++) {
        const from = bounds[i];
        const to = bounds[i + 1];
        const active = ranges.filter((r) => r.start <= from && r.end >= to);

        // Keep the tags that stay open, close the rest (innermost first) and open the new ones
        let keep = 0;
        while (keep < open.length && keep < active.length && open[keep] === active[keep]) {
            keep++;
        }
        for (let j = open.length - 1; j >= keep; j--) {
            html += "</" + tagNames[open[j].type] + ">";
        }
        for (let j = keep; j < active.length; j++) {
            html += "<" + tagNames[active[j].type] + ">";
        }
        open = active;
        html += escapeHtml(text.slice(from, to));
    }
    for (let j = open.length - 1; j >= 0; j--) {
        html += "</" + tagNames[open[j].type] + ">";
    }
    return html;
}

export { normalizeForSearch, escapeHtml, htmlToText, truncateHtml, bindTruncationToggles, applyFormatTags };


// This class represents the "weblinktext" data type used in the table manager.
// It extends the "text" data type to render web links. The data for this data type is expected to be an object
// containing two properties: "anchor_href" and "anchor_content".
// anchor_content is plain text, or a formatted value ({content, formatting}) whose format tags are applied for display.
// An optional "anchor_html" property supplies markup (e.g. sub/superscripts) to display in place of anchor_content.


/**
 * Data type for web link columns. Cell data is an object with anchor_href and anchor_content, and optionally
 * anchor_html. Displays the content as a link that opens in a new tab, truncated as Text truncates, and searches,
 * orders and filters on the link text. Other values, such as the plain option values the server sends, are handled as
 * Text handles them.
 * @extends Text
 */
class WebLinkText extends Text {

    /**
     * Values that are not links but are falsy (e.g. an empty string) display nothing.
     * @param {*} data - The cell data.
     * @returns {*} The display markup.
     */
    displayValue(data) {
        return data ? super.displayValue(data) : "";
    }

    /**
     * The text of a link as the user reads it: anchor_content (plain, or a formatted value's content), otherwise
     * anchor_html with its markup removed. anchor_content comes first, as with anchor_html it is the plain label sent
     * for filtering and export (e.g. a structure code beside an icon).
     * @param {*} v - The link object, or another cell value.
     * @returns {string} The link text, or an empty string if there is none.
     */
    plainText(v) {
        if (!this._isLink(v)) {
            return super.plainText(v);
        }
        const content = v.anchor_content;
        if (content !== null && content !== undefined) {
            return typeof content === "object" ? String(content.content ?? "") : String(content);
        }
        return v.anchor_html === null || v.anchor_html === undefined ? "" : htmlToText(String(v.anchor_html));
    }

    /**
     * The markup for a link's text, before truncation: anchor_html as given (trusted, server-built), a formatted
     * anchor_content with its format tags, or a plain anchor_content escaped.
     * @param {*} v - The link object, or another cell value.
     * @returns {string} The markup.
     */
    displayHtml(v) {
        if (!this._isLink(v)) {
            return super.displayHtml(v);
        }
        if (v.anchor_html !== null && v.anchor_html !== undefined) {
            return String(v.anchor_html);
        }
        const content = v.anchor_content;
        if (content !== null && typeof content === "object") {
            return applyFormatTags(content.content, content.formatting);
        }
        return escapeHtml(content === null || content === undefined ? "" : String(content));
    }

    /**
     * Wraps a link's display markup in an anchor to anchor_href that opens in a new tab. Without an href the markup is
     * shown unlinked.
     * @param {*} value - The link object.
     * @param {string} html - The (possibly truncated) display markup.
     * @returns {string} The markup.
     */
    _wrapDisplay(value, html) {
        if (!this._isLink(value) || !value.anchor_href) {
            return html;
        }
        const link = document.createElement("a");
        link.setAttribute("href", value.anchor_href);
        link.setAttribute("target", "_blank");
        link.innerHTML = html;
        return link.outerHTML;
    }

    /**
     * @param {*} v - A cell value.
     * @returns {boolean} True if the value is a link object.
     */
    _isLink(v) {
        return v !== null && typeof v === "object";
    }
}

export { WebLinkText };


// This class represents the "weblinktextlist" data type used in the table manager.
// It renders a list of web links in one cell. The data for this data type is expected to be an array of link objects,
// each in the format used by "weblinktext" (anchor_href, anchor_content, anchor_html).
// The optional max_list_items column property limits how many links the cell shows; the rest are reached through a
// "more" icon that opens a popup listing every link.


/**
 * Data type for columns holding a list of web links. Cell data is an array of WebLinkText link objects. The cell shows
 * the links separated by " / ", each truncated to max_display_length, up to max_list_items of them. A "more" icon
 * opens a popup listing all the links in full.
 * @extends ListBase
 */
class WebLinkTextList extends ListBase {
    static itemClass = WebLinkText;
    separator = "; ";

    /**
     * Displays the first max_list_items links, each rendered as WebLinkText renders it. A list gets one "more" icon,
     * opening the popup with every link, if links are hidden or if any shown link is truncated (as the icon on the
     * truncated text would otherwise be a second icon). A single link just keeps the expand icon of its truncated text.
     * @param {Array<Object>} data - The cell data.
     * @returns {string} The display markup.
     */
    displayValue(data) {
        const links = listItems(data);
        const maxItems = this.column.max_list_items;
        const maxLength = this.column.max_display_length;
        const visible = maxItems ? links.slice(0, maxItems) : links;
        const anyTruncated = links.length > 1 && maxLength > 0 &&
            visible.some((link) => this.item.plainText(link).length > maxLength);
        if (links.length === visible.length && !anyTruncated) {
            return links.map((link) => this.item.renderHtml(link, maxLength)).join(this.separator);
        }

        // Shown links keep their "..." but not their own expand icons
        const visibleHtml = visible.map((link) => this.item.renderHtml(link, maxLength, false)).join(this.separator);

        const moreLink = document.createElement("a");
        moreLink.setAttribute("href", "#");
        moreLink.classList.add("tm-link-list-more");
        moreLink.innerHTML = "<img width='12px' title='Show more' height='12px' src='/static/home/images/plus_grey.png'>";

        // Kept on one line, so the "more" icon is always beside the last visible link
        const noWrapSpan = document.createElement("span");
        noWrapSpan.classList.add("tm-link-list-no-wrap");
        noWrapSpan.innerHTML = visibleHtml + this.separator + moreLink.outerHTML;
        noWrapSpan.style.whiteSpace = "nowrap";
        return noWrapSpan.outerHTML;
    }

    /**
     * Hooks up the expand icon of a single truncated link, and the "more" icon that opens the popup listing every link.
     * @param {HTMLElement} cell - The rendered table cell.
     * @param {*} cellData - The cell data.
     * @param {*} rowData - The full row data.
     * @param {number} rowIndex - The index of the row.
     * @param {number} colIndex - The index of the column.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    eventHookup(cell, cellData, rowData, rowIndex, colIndex, tableManagerReference) {
        bindTruncationToggles(cell);
        this._bindListPopup(cell, ".tm-link-list-more", cellData);
    }
}

export { WebLinkTextList };




/**
 * Creates button instances for the table manager by button type name.
 * Button classes are kept in a registry keyed by the name used in the table specification.
 */
class ButtonFactory {
    _buttonTypes = {};

    /**
     * Registers the built-in button types.
     */
    constructor() {
        this.registerButtonType("excel_default", ExcelDefault);
        this.registerButtonType("excel_extended", ExcelExtended);
        this.registerButtonType("clear_filters_default", ClearFiltersDefault);
        this.registerButtonType("clear_selection_default", ClearSelectionDefault);
        this.registerButtonType("best_resolution_toggle", ShowBestResolution);
        this.registerButtonType("closest_to_human_toggle", ShowClosestToHuman);
        this.registerButtonType("representative_toggle", ShowRepresentatives);
        this.registerButtonType("column_visibility", ColumnVisibility);
        this.registerButtonType("align_sequences_structures", AlignStructureSequencesButton);
        this.registerButtonType("align_sequences_models", AlignModelSequencesButton);
        this.registerButtonType("download_structures", DownloadStructuresButton);
        this.registerButtonType("download_models", DownloadModelsButton);
        this.registerButtonType("download_ligand_complex_models", DownloadLigandComplexModelsButton);
        this.registerButtonType("superposition_structures", SuperposeStructuresButton);
        this.registerButtonType("superposition_models", SuperposeModelsButton);
        this.registerButtonType("copy_uniprot_ids", CopyUniprotButton);
        this.registerButtonType("copy_pdb_ids", CopyPdbButton);
    }

    /**
     * Registers a button class so it can be created by {@link ButtonFactory#getButtonType}.
     * @param {string} buttonName - Name used to reference the button in the table specification.
     * @param {Function} buttonClass - Button class to instantiate. It is constructed with the table manager reference.
     */
    registerButtonType(buttonName, buttonClass) {
        this._buttonTypes[buttonName] = buttonClass;
    }

    /**
     * Creates a button instance for a registered button type.
     * @param {string} buttonTypeName - Registered name of the button type.
     * @param {Object} tableManagerReference - The TableManager instance the button operates on.
     * @returns {Object|undefined} The new button instance, or undefined if the type is not registered.
     */
    getButtonType(buttonTypeName, tableManagerReference) {
        if (!this._buttonTypes[buttonTypeName]) {
            console.error(`Button type "${buttonTypeName}" is not registered with TableManager.`);
            return undefined;
        }
        return new this._buttonTypes[buttonTypeName](tableManagerReference);
    }
}

export { ButtonFactory }




// This class is responsible for managing the different cell style types used in the table manager.
// It facilitates dynamic initialization of cell styler instances by calling the constructor for the
// cell style class associated with the style type (e.g. 'categorical', 'gradient_greyscale').
// New cell styles can be registered with the factory, allowing for easy extension of the table manager's
// capabilities without modifying the core codebase.

/**
 * Creates cell style instances for the table manager by style type name.
 * Style classes are kept in a registry keyed by the `type` field of a cell style configuration.
 */
class CellStyleFactory {
    _cellStylers = {};

    /**
     * Registers the built-in cell style types.
     */
    constructor() {
        this.registerCellStyler("categorical", Categorical);
        this.registerCellStyler("gradient_greyscale", NumericGradientGrayscale);
    }

    /**
     * Registers a cell style class so it can be created by {@link CellStyleFactory#getStyler}.
     * @param {string} cellStyleName - Style type name used in the cell style configuration.
     * @param {Function} cellStyleClass - Style class to instantiate. It is constructed with the arguments passed to getStyler, followed by the style configuration.
     */
    registerCellStyler(cellStyleName, cellStyleClass) {
        this._cellStylers[cellStyleName] = cellStyleClass;
    }

    /**
     * Creates a cell style instance for the given style configuration.
     * @param {Object} styleConfig - Cell style configuration. Must include a registered `type`.
     * @param {Object} cell - The table cell being styled.
     * @param {*} cellData - The data from the datasource associated with the cell.
     * @param {Object} rowData - The data for the row containing the cell.
     * @param {number} rowIndex - Index of the row in the table.
     * @param {number} colIndex - Index of the column in the table.
     * @param {Object} tableManagerReference - The TableManager instance the style operates on.
     * @param {string} columnJsonId - Identifier of the column in the table data.
     * @returns {Object} The new cell styler instance.
     * @throws {Error} If `type` is missing from the configuration or is not registered.
     */
    getStyler(styleConfig, cell, cellData, rowData, rowIndex, colIndex, tableManagerReference, columnJsonId) {

        if (!styleConfig.type) {
            throw new Error('cellStyle missing required "type" field');
        }

        const { type } = styleConfig;
        if (!this._cellStylers[type]) {
            throw new Error(`Style provider "${type}" is not registered.`);
        }

        return new this._cellStylers[type](cell, cellData, rowData, rowIndex, colIndex, tableManagerReference, styleConfig, columnJsonId);
    }
}

export { CellStyleFactory }



// This class is responsible for managing the different data types used in the table manager.
// It facilitate dynamic initialization of data types by calling the constructor for the
// data type class associated with the data_type string supplied in the column specification.
// A data_type name pairs a data type class, which renders the cells, with a filter class, which builds the column
// filter. The same data type class can be registered under several names with different filters.
// New data types can be registered with the factory, allowing for easy extension of the table manager's
// capabilities without modifying the core codebase.

/**
 * Creates data type instances for table columns, based on the column's `data_type`.
 * Data type and filter classes are kept in a registry keyed by the `data_type` string.
 */
class DataTypeFactory {
    _dataTypes = {};

    /**
     * Registers the built-in data types.
     */
    constructor() {
        // Dates are shown as given (ISO strings sort chronologically), so they need no data type of their own
        this.registerDataType("date", DataTypeBase, DateRangeFilter);
        this.registerDataType("numeric", Numeric, NumericRangeFilter);
        this.registerDataType("text", Text, TextFilter);
        this.registerDataType("textselect", Text, SelectFilter);
        this.registerDataType("textlist", TextList, TextFilter);
        // Select filter over the list's distinct items; a chosen item matches every row listing it
        this.registerDataType("textlistselect", TextList, SelectFilter);
        this.registerDataType("weblinktext", WebLinkText, TextFilter);
        this.registerDataType("weblinktextselect", WebLinkText, SelectFilter);
        this.registerDataType("weblinktextlist", WebLinkTextList, TextFilter);
        this.registerDataType("weblinktextlistselect", WebLinkTextList, SelectFilter);
        this.registerDataType("referencelist", ReferenceList);
        this.registerDataType("checkbox", Checkbox);
    }

    /**
     * Registers a data type class so it can be created by {@link DataTypeFactory#createDataType}.
     * @param {string} dataTypeName - Name used as the `data_type` in the column specification.
     * @param {Function} dataTypeClass - Data type class to instantiate. It is constructed with the column and the filter class.
     * @param {Function|null} [filterClass=null] - Filter class for the column (a FilterBase subclass), or null for no filter.
     */
    registerDataType(dataTypeName, dataTypeClass, filterClass = null) {
        this._dataTypes[dataTypeName] = { dataTypeClass, filterClass };
    }

    /**
     * Creates the data type instance owned by the column. The instance keeps a reference to the column to read its
     * specification, and creates the column's filter.
     * @param {Object} column - Column specification. Its `data_type` selects the data type and filter classes.
     * @returns {Object} The new data type instance.
     * @throws {Error} If the column's `data_type` is not registered.
     */
    createDataType(column) {
        const registered = this._dataTypes[column.data_type];
        if (!registered) {
            throw new Error(`Data type "${column.data_type}" is not registered.`);
        }
        return new registered.dataTypeClass(column, registered.filterClass);
    }
}

export { DataTypeFactory };


// This is the base class for the column filters used in the table manager.
// A filter builds the control in the column's filter header cell and applies what the user enters through the table
// manager's data source. Filters are separate from data types, so any data type can be paired with any filter in the
// data type factory (e.g. a web link column filtered with a select).

/**
 * Base class for column filters. Each data type instance owns at most one filter (dataType.filter), created with the
 * data type. The data type passes its createFilterInterface, afterTableCreated and afterDataLoaded hooks on to it.
 */
class FilterBase {
    /**
     * @param {Object} dataType - The data type the filter belongs to. Its column is the column filtered, and its
     * plainText and searchText methods turn cell values into text.
     */
    constructor(dataType) {
        this.dataType = dataType;
    }

    /** The column specification of the filtered column. */
    get column() {
        return this.dataType.column;
    }

    /**
     * Creates the filter control for the column header. Runs while the header is built, before the DataTable exists,
     * so it should only create elements. Only called for columns that allow filtering.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {HTMLElement|HTMLElement[]|false} The filter element(s), or false for none.
     */
    createInterface(tableManagerReference) {
        return false;
    }

    /**
     * Hook for setup that needs the DataTable but not its data, such as initialising filter plugins.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    afterTableCreated(tableManagerReference) {
    }

    /**
     * Hook for setup that needs the initial table data, such as populating options.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {Promise<void>|void} A promise if the setup is asynchronous.
     */
    afterDataLoaded(tableManagerReference) {
    }

    /**
     * Creates a filter control element with the attributes and classes every filter uses.
     * @param {string} tagName - The element to create, e.g. "input" or "select".
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @param {string} idSuffix - Appended to the element id, e.g. "_min" for one input of a pair.
     * @param {string} filterClass - The class naming the kind of filter, e.g. "text-filter".
     * @returns {HTMLElement} The element.
     */
    _createControl(tagName, tableManagerReference, idSuffix, filterClass) {
        const column = this.column;
        const control = document.createElement(tagName);
        control.setAttribute("data-field", column.json_id);
        // Prefix id with table id to avoid collisions when multiple tables have the same column on one page
        control.setAttribute("id", tableManagerReference.tableId + "_" + column.json_id + "_search" + idSuffix);
        control.classList.add("col-filter", filterClass);
        if (column.cssClassFilterInput) {
            control.classList.add(column.cssClassFilterInput);
        }
        return control;
    }
}

export { FilterBase };


// Range filters: a pair of inputs giving an inclusive lower and upper bound. An empty or invalid input leaves that
// bound open, and clearing both removes the filter. The numeric and date filters differ only in their inputs, the event
// that applies the range and how a bound is read.


/**
 * Base class for range filters. Subclasses set the fields below and may override parseBound.
 * @extends FilterBase
 */
class RangeFilter extends FilterBase {
    /** The filter type sent to the data source, e.g. "numericrange". */
    filterType;
    /** The class naming the kind of filter on both inputs. */
    filterClass;
    /** The input event that applies the range. */
    applyEvent = "change";
    /** Extra attributes for the lower ("min") and upper ("max") input. */
    inputAttributes = { min: {}, max: {} };

    /**
     * Reads one bound from its input's value.
     * @param {string} value - The input's value.
     * @returns {*} The bound, or null to leave it open.
     */
    parseBound(value) {
        return value || null;
    }

    /**
     * Creates the lower and upper inputs. Either one applies the range when its applyEvent fires.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {HTMLInputElement[]} The lower and upper inputs, in that order.
     */
    createInterface(tableManagerReference) {
        const inputs = ["min", "max"].map((bound) => {
            const input = this._createControl("input", tableManagerReference, "_" + bound, this.filterClass);
            for (const [name, value] of Object.entries(this.inputAttributes[bound])) {
                input.setAttribute(name, value);
            }
            return input;
        });

        // The range is applied through the data source: as a JSON {"min", "max"} search server-side, or a search
        // function on the column client-side.
        const [min, max] = inputs;
        const applyRange = () => tableManagerReference.dataSource.applyColumnFilter(
            this.column,
            { type: this.filterType, min: this.parseBound(min.value), max: this.parseBound(max.value) }
        );
        inputs.forEach((input) => input.addEventListener(this.applyEvent, applyRange));
        return inputs;
    }
}

/**
 * Numeric range filter: "Min" and "Max" inputs, applied when an input loses focus. Input that is not a number leaves
 * that bound open.
 * @extends RangeFilter
 */
class NumericRangeFilter extends RangeFilter {
    filterType = "numericrange";
    filterClass = "numericrange-filter";
    applyEvent = "blur";
    inputAttributes = { min: { placeholder: "Min" }, max: { placeholder: "Max" } };

    parseBound(value) {
        const number = parseFloat(value);
        return Number.isFinite(number) ? number : null;
    }
}

/**
 * Date range filter: two date pickers, applied when a picker changes. A date input's value is "" or a valid
 * YYYY-MM-DD string, so an empty picker leaves that bound open.
 * @extends RangeFilter
 */
class DateRangeFilter extends RangeFilter {
    filterType = "daterange";
    filterClass = "daterange-filter";
    applyEvent = "change";
    inputAttributes = {
        min: { type: "date", title: "From (inclusive)" },
        max: { type: "date", title: "To (inclusive)" },
    };
}

export { RangeFilter, NumericRangeFilter, DateRangeFilter };


// A select filter: a select2 multi-select of the column's values.
// The options come from the table manager's data source (the loaded rows client-side, the options endpoint server-side).


/**
 * select2 multi-select filter. The options are the column's distinct values as plain text. Typed-in values are
 * accepted as tags and matched with a contains search, chosen options match exactly.
 * @extends FilterBase
 */
class SelectFilter extends FilterBase {

    /** select2 configuration, passed to select2 when the filter is initialised. */
    select2options = {
        multiple: true,
        closeOnSelect: true,
        dropdownAutoWidth: true,
        placeholder: "Select...",
        tags: true,
        allowClear: true,
        // Compares the typed text and the option text normalised, so "D4" finds "D₄". Display text is left unchanged.
        matcher: (params, data) => {
            // Show everything when nothing has been typed, and keep group headers
            if (!params.term || params.term.trim() === "" || !data.text) {
                return data;
            }
            const term = normalizeForSearch(params.term).toLowerCase();
            return normalizeForSearch(data.text).toLowerCase().includes(term) ? data : null;
        }
    };

    /** The select element, kept so the later hooks use it directly instead of looking it up by id. */
    select = null;

    /**
     * Creates the select element. It is turned into a select2 control later, in afterTableCreated.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {HTMLSelectElement|HTMLDivElement} The select, or a wrapper holding it and the symbol popup button if
     * show_symbol_popup is set.
     */
    createInterface(tableManagerReference) {
        this.select = this._createControl("select", tableManagerReference, "", "select-filter");
        this.select.setAttribute("name", tableManagerReference.tableId + "_" + this.column.json_id + "_select");

        // Without a symbol popup the select is returned bare
        const wrapper = document.createElement("div");
        wrapper.classList.add("tm-text-filter-wrapper");
        wrapper.appendChild(this.select);
        if (!addSymbolPopupIfEnabled(this.column, wrapper, () => this._getSearchField())) {
            return this.select;
        }
        return wrapper;
    }

    /**
     * Finds the text box select2 uses for typing in the filter, which is where symbols from the popup are inserted.
     * @returns {HTMLInputElement|null} The search field, or null if select2 has not been initialised yet.
     */
    _getSearchField() {
        return $(this.select).next(".select2-container").find(".select2-search__field")[0] ?? null;
    }

    /**
     * Initialises select2 on the select and listens for changes. Runs once the header is in the DOM.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    afterTableCreated(tableManagerReference) {
        if (!this.select) {
            return;
        }
        $(this.select).select2(this.select2options);
        $(this.select).on("change", (e) => this.onChange(e, tableManagerReference));
    }

    /**
     * Fills the select with the column's distinct values once the table's data has loaded.
     * @async
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {Promise<void>}
     */
    async afterDataLoaded(tableManagerReference) {
        if (!this.select) {
            return;
        }
        const options = await tableManagerReference.dataSource.getOptions(this.column);
        this._populateOptions(options);
    }

    /**
     * Applies the selected values as a text filter. Typed-in tags use a contains match, and chosen options match exactly.
     * Does nothing while filters are being cleared.
     * @param {Event} e - The select2 change event. Its target is the select element.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     */
    onChange(e, tableManagerReference) {
        // If we are in the process of clearing filters, we don't want to trigger
        // a redraw as it will be done after all filters have been cleared.
        if (tableManagerReference.state.clearingFilters) {
            return;
        }

        // Work from the selected items only. Each carries its <option> element, which select2 marks with
        // data-select2-tag="true" when the user typed the value in rather than choosing an existing option.
        const terms = $(e.target).select2("data").map((o) => ({
            // NFKC normalised so chosen options and typed tags match the normalised filter data
            // (client-side) and the normalised database column (server-side) in the same way
            value: normalizeForSearch(o.text),
            contains: o.element?.dataset?.select2Tag === "true"
        }));

        // Redraws only if the filter has changed
        tableManagerReference.dataSource.applyColumnFilter(this.column, { type: "text", terms: terms });
    }

    /**
     * Adds one option to the select per distinct normalised value, labelled with its plain text (e.g. "PIP₃"). Values
     * that are equal once normalised (e.g. "PIP₃" and "PIP3") share one option, as they match the same rows. Null and
     * empty values get no option. Options are ordered by their normalised text.
     * @param {Array<*>|null|undefined} data - The column values: raw cell data client-side, database values
     *   server-side; single items for list columns. Logs a warning and adds nothing if empty.
     */
    _populateOptions(data) {
        if (!data || data.length === 0) {
            console.warn("No data available to populate select filter options for column " + this.column.json_id);
            return;
        }

        const labels = new Map(); // normalised text -> label, first label seen wins
        for (const value of data) {
            const label = this.dataType.optionText(value);
            const key = normalizeForSearch(label);
            if (key !== "" && !labels.has(key)) {
                labels.set(key, label);
            }
        }

        [...labels.keys()].sort().forEach((key) => {
            const option = document.createElement("option");
            // onChange normalises the label, so the option value only needs to be unique
            option.value = labels.get(key);
            option.textContent = labels.get(key);
            this.select.appendChild(option);
        });
    }
}

export { SelectFilter };


// The Greek symbol button and popup that the text and select filters can show beside their input, set by the column's
// show_symbol_popup property.


const GREEK_SYMBOLS = [
    { label: "α", name: "alpha" },
    { label: "β", name: "beta" },
    { label: "γ", name: "gamma" },
    { label: "Δ", name: "delta_uppercase" },
    { label: "δ", name: "delta" },
    { label: "ε", name: "epsilon" },
    { label: "κ", name: "kappa" },
    { label: "μ", name: "mu" },
    { label: "φ", name: "phi" },
	{ label: "Φ", name: "phi_uppercase" }
];

/**
 * Adds the symbol button and popup to a filter wrapper if the column has show_symbol_popup set. Clicking a symbol
 * appends it to the text input.
 * @param {Object} column - The column specification.
 * @param {HTMLElement} wrapper - The filter wrapper to append the button and popup to.
 * @param {function(): (HTMLInputElement|null)} getTextInput - Returns the text input to insert symbols into. Called on
 * each click, so the input may be created later (e.g. the select2 search field).
 * @returns {boolean} True if the button and popup were added.
 */
function addSymbolPopupIfEnabled(column, wrapper, getTextInput) {
    if (!column.show_symbol_popup) {
        return false;
    }

    const popup = document.createElement("div");
    popup.classList.add("tm-symbol-popup");

    for (const { label, name } of GREEK_SYMBOLS) {
        const item = document.createElement("button");
        item.type = "button";
        item.title = name;
        item.textContent = label;
        item.classList.add("tm-symbol-popup-item");
        const insertSymbol = () => {
            const input = getTextInput();
            if (!input) {
                return;
            }
            input.value += label;
            // Lets listeners such as select2's search box react to the inserted symbol
            input.dispatchEvent(new Event("input", { bubbles: true }));
            input.focus();
        };
        item.addEventListener("mousedown", (e) => {
            e.preventDefault();
            // Focusing the select2 search field below opens its dropdown. If this mousedown then bubbled to the
            // document, select2's outside-click handler would close the dropdown again and clear the typed symbol.
            e.stopPropagation();
            insertSymbol();
        });
        // Keyboard (Enter/Space) and assistive-technology activation dispatch only click, with no mousedown. A real
        // mouse click has detail >= 1 and was already handled on mousedown, so only handle detail === 0 here.
        item.addEventListener("click", (e) => {
            if (e.detail === 0) {
                insertSymbol();
            }
        });
        popup.appendChild(item);
    }

    const symbolBtn = document.createElement("button");
    symbolBtn.type = "button";
    symbolBtn.textContent = "Ω";
    symbolBtn.classList.add("tm-symbol-button");
    symbolBtn.addEventListener("click", (e) => {
        e.stopPropagation();
        const opening = !popup.classList.contains("tm-open");
        popup.classList.toggle("tm-open");
        if (opening) {
            const rect = symbolBtn.getBoundingClientRect();
            popup.style.left = (rect.left + window.scrollX) + "px";
            popup.style.top = (rect.bottom + window.scrollY) + "px";
        }
    });

    registerPopupForOutsideClick(popup, symbolBtn);
    // Attached to the body rather than the filter wrapper, so the table header does not clip it. Being detached from
    // the button, it is closed on scroll instead of following it.
    document.body.appendChild(popup);
    window.addEventListener("scroll", (e) => {
        if (!popup.contains(e.target)) {
            popup.classList.remove("tm-open");
        }
    }, true);

    wrapper.append(symbolBtn);
    return true;
}

export { addSymbolPopupIfEnabled };


// A free text filter: an input whose text is matched against the column's values.


/**
 * Text input filter. The text is applied when the input loses focus or Enter is pressed. Text matching one of the
 * column's values exactly filters on that value, other text with a contains match.
 * @extends FilterBase
 */
class TextFilter extends FilterBase {

    // Incremented by every apply and by Clear Filters. Server-side, getOptions() is asynchronous, so an apply that
    // finds the id changed when it resumes has been superseded and drops its result.
    _applyId = 0;

    /**
     * Creates the text input, wrapped with the symbol popup button if show_symbol_popup is set.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {HTMLDivElement} The filter wrapper.
     */
    createInterface(tableManagerReference) {
        const input = this._createControl("input", tableManagerReference, "", "text-filter");
        input.addEventListener("blur", () => this.apply(input.value, tableManagerReference));
        input.addEventListener("keydown", (e) => {
            if (e.key === "Enter") {
                this.apply(input.value, tableManagerReference);
            }
        });

        // Invalidate any apply still waiting for options, so it can't reapply text Clear Filters has just removed
        tableManagerReference.eventPubSub.subscribe("filtersCleared", () => { this._applyId++; });

        const wrapper = document.createElement("div");
        wrapper.classList.add("tm-text-filter-wrapper");
        wrapper.appendChild(input);
        addSymbolPopupIfEnabled(this.column, wrapper, () => input);
        return wrapper;
    }

    /**
     * Applies typed text as the column filter. If the text matches one of the column's options exactly, it filters on
     * that value. Otherwise it filters with a contains match. Empty text clears the filter. Does nothing while filters
     * are being cleared.
     * @async
     * @param {string} text - The typed text.
     * @param {Object} tableManagerReference - The table manager that owns the table.
     * @returns {Promise<void>}
     */
    async apply(text, tableManagerReference) {
        // If we are in the process of clearing filters, we don't want to trigger a redraw as it will be done after all filters have been cleared.
        if (tableManagerReference.state.clearingFilters) {
            return;
        }

        // Each call supersedes any earlier one still waiting on the options (see _applyId)
        const applyId = ++this._applyId;

        const dataSource = tableManagerReference.dataSource;
        const searchValue = normalizeForSearch(text.trim());

        // An empty input gives no terms, which clears the filter
        const terms = [];
        if (searchValue !== "") {
            // The column's unique values as normalised plain text, comparable with the normalised search value.
            // Client-side these are the raw cell data (strings, {content, formatting} objects or links), server-side
            // the raw database values.
            const options = await dataSource.getOptions(this.column);
            // The options may arrive after Clear Filters or a newer apply; the stale text must not be applied then
            if (applyId !== this._applyId) {
                return;
            }
            const searchOptions = new Set(options.map((option) => normalizeForSearch(this.dataType.optionText(option))));

            // If the search value is not one of the unique values, use a "contains" search to allow for partial matches.
            // List columns always use "contains", which matches within each item and so also finds a whole item.
            const isList = this.dataType instanceof ListBase;
            terms.push({ value: searchValue, contains: isList || !searchOptions.has(searchValue) });
        }

        // Redraws only if the filter has changed
        dataSource.applyColumnFilter(this.column, { type: "text", terms: terms });
    }
}

export { TextFilter };



// This class represents the TableManager, which is responsible for managing the data table and its associated columns, filters, and rendering logic.
// The TableManager interacts with the back end TableProvider to fetch configuration and content data, then initializes a DataTable with the appropriate settings and column definitions.
// TableManager supports both server-side and client-side processing modes, allowing for flexible handling of large datasets and dynamic filtering capabilities.

class TableManager {

  /**
   * Constructs a new TableManager instance.
   * @param {Array} columnSpecification - An array of column specification objects defining the properties and behaviors of each column in the data table.
   * @param {string} tableId - The ID of the HTML table element to be managed by the TableManager.
   * @param {Promise|null} waitSignal - An optional Promise that, when provided, will delay the initialization of the TableManager until it resolves. This can be used to wait for external data or conditions before proceeding with table setup.
  **/
  constructor(
    columnSpecification,
    tableId
  ) {
    this.dataTypeFactory = new DataTypeFactory();
    this.cellStyleFactory = new CellStyleFactory();
    this.buttonFactory = new ButtonFactory();

    //registry of events and corresponding event handlers that can be attached to table cells, rows, or content
    this.eventRegistry = new TableEventRegister();
    
    // Injector registries used for registering custom function to inject content into table cells, primary header cells and super-header cells
    this.superHeaderInjectors = new SuperHeaderInjectorRegister();
    this.primaryHeaderInjectors = new CellInjectorRegister();
    this.filterHeaderInjectors = new CellInjectorRegister();
    this.cellInjectors = new CellInjectorRegister();

    // Event publisher/subscriber instance used for broadcasting events to subscribers
    this.eventPubSub = new EventPubSub();

    // FetchCache instance used for caching results of server-side fetches
    this.cache = new FetchCache();

    // Category count labels ({ col, label }), all updated together by a single handler
    this.categoryCountCells = [];
    // Incremented per count request so a superseded (slower) response can't overwrite a newer one
    this.categoryCountRequestId = 0;

    // Header cells ({ col, th }) in the primary, category count and filter rows that carry column group boundary borders.
    // The borders depend on which columns are visible, so they are recomputed whenever column visibility changes.
    this.groupBoundaryCells = [];

    this.columns = this.initialiseColumns(columnSpecification);
    this.tableId = tableId;

    // Resolves with the DataTables API once the table is initialised and its initial data loaded; rejects if
    // initialisation fails. Setup that needs the data (filter options, counts, the checkbox search set) waits for it,
    // so it never depends on when DataTables fires its init event relative to the TableManager's own setup.
    this.ready = new Promise((resolve, reject) => {
      this._resolveReady = resolve;
      this._rejectReady = reject;
    });
    // initialiseDataTable reports failures itself; this stops a rejection nobody awaits from also being reported as unhandled
    this.ready.catch(() => {});

    // A general purpose state object that can be used to store any additional information or state that may be needed by the TableManager or its associated components.
    this.state = {};

    // If any of the columns are of type "checkbox", initialize a Map to track the active checkboxes and their associated data.
    if (this.columns.some((col) => col.data_type === "checkbox")) {
      this.state.activeCheckBoxes = new Map(); // Map of checkboxes that are currently checked, with checkbox id as key and checkbox cell data ({id, data}) as value
      this.state.currentSearchCheckBoxes = new Map(); // Map of checkboxes that are currently in the search results, with checkbox id as key and checkbox cell data ({id, data}) as value
    }
  }

  /**
   * Initialize the columns based on the provided column specifications. 
   * @param {Array} columnSpecification - An array of column specification objects defining the properties and behaviors of each column in the data table.
   * @returns {Array} An array of initialized Column instances.
  **/   
  initialiseColumns(columnSpecification) {
    return columnSpecification.map(
      (colSpec) =>
        new Column(colSpec, this.dataTypeFactory),
    );
  }

  /**
   * This method initializes the DataTable with the provided options, setting up the table structure, headers, and filters based on the column specifications.
   * Initialisation runs in a fixed order:
   *  1. The whole table header (super-header, title, category count and filter rows) is built, so DataTables knows every row.
   *  2. The DataTable is created.
   *  3. Setup that needs the DataTables API but not the data (data type afterTableCreated hooks, event publishing, buttons).
   *  4. Once the initial data is loaded (this.ready), setup that needs the data (data type afterDataLoaded hooks,
   *     category counts, the checkbox search set), followed by the subscriptions that keep it up to date.
   * @param {Object} dataTableOptions -  Object containing the configuration options for initializing the DataTable, including column definitions, server-side processing settings, and any custom callbacks.
   */
  initialiseDataTable(dataTableOptions) {

    try {
      if (this._columnIndexesAbsent()) {
        // If no columns have col_idx, we assume they are in the correct order and assign col_idx based on their position in the array
        this._createColumnIndexes();
      } else {
        this.validateColumnSpecifications();
      }
    } catch (error) {
      alert(
        "Error in column specifications during DataTable initialisation:" + error.message
      );
      this._rejectReady(error);
      return;
    }

    // Placeholder shown in display mode for null cell values (e.g. "-"); must be set before the DataTable renders any cells
    this.nullValuePlaceholder = dataTableOptions.nullValuePlaceholder ?? "-";

    // The data source hides the processing mode from the columns, cell styles and counts; it must exist before the
    // DataTable is created, as cells can be rendered (and styled) during initialisation
    this.dataSource = dataTableOptions.serverSide === true ? new ServerDataSource(this) : new ClientDataSource(this);

    // Configure client-side caching of the AJAX response)
    this.dataSource.configureDataCache(dataTableOptions);

    // -- 1. Table structure -- //
    // Set table to fixed width if fixedWidthTable is true, required for setting column widths using Datatables "width" option
    this._applyFixedAutoTableClass(dataTableOptions, this.tableId);

    // Every header row is in place before DataTables reads the header, so it lays them all out: it removes the cells of
    // hidden columns, adjusts the super-header colspans and keeps the rows aligned when column visibility changes.
    const tableComponents = this.createTableStructure(dataTableOptions);
    // Index of the primary header row within the table header; the rows above it are super-headers, the rows below
    // it (category counts, filters) are controls rather than headings
    this.titleRowIndex = tableComponents.titleRowIndex;

    if (!dataTableOptions.columns) {
      dataTableOptions.columns = this.columns.map((col) =>
        this.columnToDataTableColDef(col),
      );
    } else {
      console.log(
        "DataTable options already contains column definitions, skipping automatic column definition generation from specifications.",
      );
    }

    // The column titles, ordering and ordering icons belong to the primary header row. Without this DataTables
    // attaches ordering to every header row and takes the column title from the last non-empty row.
    if (dataTableOptions.titleRow === undefined) {
      dataTableOptions.titleRow = tableComponents.titleRowIndex;
    }

    // -- 2. DataTable -- //

    // Separate the button templates that DataTables knows about from the custom buttons that the ButtonFactory will handle, 
    // so DataTables doesn't throw an error for unknown button types.
    const { dtButtons, customButtons } = this._separateCustomButtonsForButtonFactory(dataTableOptions);
    dataTableOptions.buttons = dtButtons;
    dataTableOptions.customButtons = customButtons; // Custom buttons are handled by the ButtonFactory, not DataTables

    // The DataTable is created with the specified options, and the reference to the DataTable API is stored in this.dataTableReference.
    this.dataTableReference = $(`#${this.tableId}`).DataTable(dataTableOptions);

    // -- 3. Setup that needs the DataTables API but not the data -- //
    this.columns.forEach((col) => col.type.afterTableCreated(this));

    // Establish formatting for cells on the boundaries of column group, and
    // re-establish it whenever column visibility changes, as the visible boundaries may change.
    this._refreshGroupBoundaries();
    this.dataTableReference.on("column-visibility.dt", () => this._refreshGroupBoundaries());

    // Set up event publishing for DataTables events that may be of interest to subscribers, such as search, order, and page events.
    this.setupDataTablesEventPublishing();

    // If any of the columns are of type "checkbox", subscribe to relevant events to help synchronise checkboxes.
    if (this.columns.some((col) => col.data_type === "checkbox")) {
      this.setupCheckboxEventSubscriptions();
    }

    this.assignOddEvenRowClasses(dataTableOptions);

    this.runButtonFactory(dataTableOptions);

    // -- 4. Setup that needs the data -- //
    // ready() runs the function straight away if DataTables already finished initialising inside its constructor
    // (e.g. data supplied inline), otherwise once the initial data has loaded.
    this.ready.then(() => this._afterDataLoaded(dataTableOptions));
    this.dataTableReference.ready(() => this._resolveReady(this.dataTableReference));
  }

  /**
   * Runs once the initial data is loaded. Each piece of data-dependent state is computed once for the loaded data and
   * then kept up to date by a search change subscription, so no change is missed or handled twice.
   * @param {Object} dataTableOptions - The options for the DataTable, used to check whether category counts are shown.
   */
  _afterDataLoaded(dataTableOptions) {
    this.columns.forEach((col) => {
      Promise.resolve()
        .then(() => col.type.afterDataLoaded(this))
        .catch((error) => console.error(`Data loaded setup failed for column ${col.json_id}:`, error));
    });

    if (dataTableOptions.showCategoryCounts) {
      this._handleColumnUniqueValueCounts(); // Initialise the category counts once the data is loaded
      this.dataSource.onSearchChange(() => this._handleColumnUniqueValueCounts()); // Update the counts whenever the table's search changes
    }

    if (this.state.masterCheckbox) {      
      this.state.masterCheckbox.updateCheckBoxSearchSet(); // Initialise the currentSearchCheckBoxes state once the data is loaded
      this.dataSource.onSearchChange(() => this.state.masterCheckbox.updateCheckBoxSearchSet()); // Update the currentSearchCheckBoxes state whenever the table's search changes
    }

    // Store the DataTable options for later use, e.g. in export
    this.dataTablesOptions = dataTableOptions; 
  }

  _applyFixedAutoTableClass(dataTableOptions, tableId){
    const tableElement = document.getElementById(tableId);
    if (tableElement) {
      if (dataTableOptions.fixedWidthTable) {
        tableElement.classList.add("fixed-width-table");
      } else {
        tableElement.classList.remove("auto-width-table");
      }
    }
  }

  _separateCustomButtonsForButtonFactory(dataTableOptions) {
    const dataTablesKnownButtons = 
    ["colOrder", "columnOrder", "colvis", "columnsToggle", "columnToggle", "columnsVisibility",
      "columnVisibility","colvisRestore","colvisGroup", "copy", "copyHtml5", "csv", "csvHtml5", 
      "excel", "excelHtml5", "pdf", "pdfHtml5", "pageLength", "print", "spacer", "collection", "split"] 
    
    let dtButtons = [] // Buttons to be handled by DataTables, either known buttons or custom buttons using the extenstion mechanism
    let customButtons = [] // Custom buttons that are not known to DataTables and will be handled by the ButtonFactory
    
    dataTableOptions.buttons?.forEach((buttonType) => {
      ((typeof buttonType === "string" 
        && dataTablesKnownButtons.includes(buttonType)) || 
        typeof buttonType === "object") 
      ? dtButtons.push(buttonType) 
      : customButtons.push(buttonType)
    });
    
    return { dtButtons, customButtons }
    
  }

  /**
   * Creates and attaches the buttons named in the buttonFactory option, using the ButtonFactory.
   * @param {Object} dataTableOptions - The options for the DataTable; buttonFactory is an array of button type names.
   */
  runButtonFactory(dataTableOptions) {
    // Create and attach buttons based on the button configurations in the dataTableOptions
    if (dataTableOptions.customButtons) {
      dataTableOptions.customButtons.forEach((buttonTypeName, idx) => {
        const button = this.buttonFactory.getButtonType(buttonTypeName, this);
        if (button) {
          button.attach(idx);
        }
      })
    };
    }

  /**
   * Applies alternating odd/even row classes to the rows displayed on the current page, and reapplies them on every
   * redraw so the striping always follows the displayed order.
   * @param {Object} dataTableOptions - The options for the DataTable; rowClassEven and rowClassOdd override the default
   *   "even_row" and "odd_row" class names.
   */
  assignOddEvenRowClasses(dataTableOptions) {

    let evenRowClass = dataTableOptions.rowClassEven ? dataTableOptions.rowClassEven :"even_row";
    let oddRowClass = dataTableOptions.rowClassOdd ? dataTableOptions.rowClassOdd :"odd_row";

    let row_class_assigner = () => {
      // Apply odd/even classes based on display position (rowLoop), not original data index (rowIdx).
      // Use page: "current" to only iterate rows visible on this page for efficiency.
      // After sort/filter, this ensures stripes alternate correctly based on what's actually displayed.
      this.dataTableReference.rows({ search: "applied", page: "current" }).every(function (_rowIdx, _tableLoop, rowLoop) {
        const row = this.node();
        if (!row) return;
        $(row).toggleClass(oddRowClass, rowLoop % 2 !== 0);
        $(row).toggleClass(evenRowClass, rowLoop % 2 === 0);
      });
    };

    // Apply the row class assigner to the current view
    row_class_assigner();

    // Reapply the row class assigner whenever the table is redrawn (sort, filter, page change)
    this.eventPubSub.subscribe('DataTableDraw', row_class_assigner);
  }

  /**
   * Republishes the DataTables search, draw, order and page events through the eventPubSub instance as
   * DataTableSearch, DataTableDraw, DataTableOrder and DataTablePage, each with the DataTables settings as data.
   */
  setupDataTablesEventPublishing() {
    //Add event listeners to the DataTable for various events (search, draw, order, page) and publish corresponding events via the eventPubSub instance.
    this.dataTableReference.on("search.dt", (e, settings) => {
      this.eventPubSub.publish("DataTableSearch", settings);
    });

    this.dataTableReference.on("draw.dt", (e, settings) => {
      this.eventPubSub.publish("DataTableDraw", settings);
    });
    
    this.dataTableReference.on("order.dt", (e, settings) => {
      this.eventPubSub.publish("DataTableOrder", settings);
    });
    
    this.dataTableReference.on("page.dt", (e, settings) => {
      this.eventPubSub.publish("DataTablePage", settings);
    });
  }

  /**
   * Subscribes to the table events that keep the checkbox column, its master checkbox and the activeCheckBoxes state
   * synchronised (DataTableDraw and checkboxStateChanged).
   */
  setupCheckboxEventSubscriptions() {
      // The currentSearchCheckBoxes state needs the data, so it is set up in _afterDataLoaded.

      // Subscribe to the DataTableDraw event to synchronise the checkboxes in the rendered rows with the activeCheckBoxes 
      // state whenever the table is redrawn (e.g. after a search, order, or page change).
      this.eventPubSub.subscribe("DataTableDraw", () => Checkbox.synchroniseVisibleCheckState(this));
      this.eventPubSub.subscribe("DataTableDraw", () => this.state.masterCheckbox.synchroniseCheckedState(this));
      
      // Subscribe to the checkboxStateChanged event to synchronise the master checkbox state whenever a checkbox is checked or unchecked.
      // The checkboxStateChanged is published by the default checkbox click handler, 
      // and should be published by any custom click handler that is registered for the checkbox column.
      this.eventPubSub.subscribe("checkboxStateChanged", () => this.state.masterCheckbox.synchroniseCheckedState(this));
  }

  /**
   * Fetches the distinct value counts from the data source and displays them in the category count cells.
   * Only the result of the most recent request is displayed; failed or superseded requests are ignored.
   * @returns {Promise<void>} A promise resolving once the counts have been displayed or discarded.
   */
  async _handleColumnUniqueValueCounts(){
    const requestId = ++this.categoryCountRequestId;
    let counts;

    try {
      counts = await this.dataSource.getDistinctCounts();
    } catch (error) {
      console.error("Fetching unique value counts failed:", error);
      return;
    }

    // A newer request has started since this one, so its result is the one to display
    if (requestId !== this.categoryCountRequestId) {
      return;
    }

    this._updateCategoryCountCells(counts);
  }

  /**
   * Builds the complete table structure before the DataTable is created: the table header with all of its rows
   * (super-header, primary header, category count and filter rows, in that order) and the table body.
   * Every header row has one cell per column, hidden columns included, because DataTables lays the header out over all
   * columns and removes the cells of hidden columns itself. Rows other than the primary header row are marked
   * data-dt-order="disable" so DataTables adds no ordering icons or listeners to them.
   * @param {Object} dataTableOptions - The options for the DataTable.
   * @returns - A dictionary-like object containing references to the table, table header, header rows and table body
   *   HTML elements, and titleRowIndex, the index of the primary header row within the table header.
   */
  createTableStructure(dataTableOptions) {
    let table = document.getElementById(this.tableId);

    if(!table) {
      throw new Error(`No table element found with id "${this.tableId}". Please ensure an HTML <table> element with this id exists in the DOM before initializing the TableManager.`);
    }

    // Scopes the shared TableManager styling (tablemanager.css). Added before DataTables initialises, so the
    // scroll-head table DataTables clones from this element carries it too.
    table.classList.add("tablemanager-standard");

    let tableHead = this._createTableHeaderSection();

    let superHeaderRow = null;
    if (this.hasSuperHeaders()) {
      this.superHeaderRowId = this.tableId + "_superHeaders";
      superHeaderRow = this._createSuperHeaderRow(this.superHeaderRowId);
      superHeaderRow.dataset.dtOrder = "disable";
      tableHead.append(superHeaderRow);
      this.populateSuperHeaders(superHeaderRow);
    }

    let primaryHeaderRow = document.createElement("tr");
    this.primaryHeaderRowId = this.tableId + "_primaryHeaders";
    primaryHeaderRow.id = this.primaryHeaderRowId;
    const titleRowIndex = tableHead.rows.length;
    tableHead.append(primaryHeaderRow);
    this.populateColumnTitleHeaders(primaryHeaderRow);

    let categoryCountsHeaderRow = null;
    if (dataTableOptions.showCategoryCounts) {
      this.categoryCountHeaderRowId = this.tableId + "_categoryCounts";
      categoryCountsHeaderRow = this._createCategoryCountHeaderRow(this.categoryCountHeaderRowId);
      categoryCountsHeaderRow.dataset.dtOrder = "disable";
      tableHead.append(categoryCountsHeaderRow);
      this.createCategoryCountHeaderCells(categoryCountsHeaderRow);
    }

    let filterHeaderRow = null;
    if (this._hasFilters()) {
      this.filterHeaderRowId = this.tableId + "_filterHeaders";
      filterHeaderRow = this._createFilterHeaderRow(this.filterHeaderRowId);
      filterHeaderRow.dataset.dtOrder = "disable";
      tableHead.append(filterHeaderRow);
      this.populateFilterHeaders(filterHeaderRow);
    }

    let tableBody = document.createElement("tbody");
    tableBody.id = this.tableId + "_body";

    table.prepend(tableHead);
    table.append(tableBody);

    return {
      table: table,
      tableHead: tableHead,
      superHeaderRow: superHeaderRow,
      primaryHeaderRow: primaryHeaderRow,
      categoryCountsHeaderRow: categoryCountsHeaderRow,
      filterHeaderRow: filterHeaderRow,
      tableBody: tableBody,
      titleRowIndex: titleRowIndex,
    };
  }

  //-------------------------/
  //                         /
  //  Table header creation  /
  //                         /
  //-------------------------/

  /**
   * Creates the <thead> section of the table and assigns it an ID based on the table's ID.
   * @returns {HTMLElement} The created <thead> element.
   */
  _createTableHeaderSection() {
    const tableHead = document.createElement("thead");
    this.headerSetId = this.tableId + "_headerSet";
    tableHead.id = this.headerSetId;
    return tableHead;
  }

  /**
   * Registers a header cell whose column group boundary borders are maintained by _refreshGroupBoundaries.
   * Cells of columns without a column_group are not registered.
   * @param {HTMLElement} headerCell - The header cell to register.
   * @param {Column} column - The column the header cell belongs to.
   */
  _registerGroupBoundaryCell(headerCell, column) {
    if (column.column_group) {
      this.groupBoundaryCells.push({ col: column, th: headerCell });
    }
  }

  /**
   * Recomputes the group boundary borders of every registered header cell and of the body cells on the current page
   * from the DataTable's current column visibility.
   */
  _refreshGroupBoundaries() {
    const isVisible = (col) => this.dataTableReference.column(col.col_idx).visible();
    this.groupBoundaryCells.forEach(({ col, th }) => this.annotateColumnGroupBoundaries(th, col, this.columns, isVisible));

    // Body cells on the current page are looked up rather than registered, so paging does not accumulate references to detached cells
    const dataTable = this.dataTableReference;
    dataTable.cells({ page: "current" }).nodes().each((node) => {
      const col = this.columns[dataTable.cell(node).index().column];
      this.annotateColumnGroupBoundaries(node, col, this.columns, isVisible);
    });
  }

  /**
   * Annotates the boundaries of column groups in the table header and rows.
   * @param {HTMLElement} Cell - The cell to annotate.
   * @param {Object} currentColumn - The current column being processed.
   * @param {Array} tableColumns - The array of all columns in the table.
   * @param {Function} isVisible - Returns whether a column is currently visible.
   */
  annotateColumnGroupBoundaries(Cell, currentColumn, tableColumns, isVisible){
    if (currentColumn.column_group) {
      // Find the nearest visible column before this one (skipping hidden columns in the same group)
      let prev_col = tableColumns
        .filter((c) => c.col_idx < currentColumn.col_idx && isVisible(c))
        .sort((a, b) => b.col_idx - a.col_idx)[0];

      // Find the nearest visible column after this one (skipping hidden columns in the same group)
      let next_col = tableColumns
        .filter((c) => c.col_idx > currentColumn.col_idx && isVisible(c))
        .sort((a, b) => a.col_idx - b.col_idx)[0];

      // Left boundary: if no visible previous column or it's in a different group
      Cell.classList.toggle("col_group_boundary_left", !prev_col || prev_col.column_group !== currentColumn.column_group);

      // Right boundary: if no visible next column or it's in a different group
      Cell.classList.toggle("col_group_boundary_right", !next_col || next_col.column_group !== currentColumn.column_group);
    }
  }

  //---------------------------/
  //  Super(/grouped) headers  /
  //---------------------------/

  /**
   * Checks if all columns have a column_group property defined, indicating that super-headers should be created for the table.
   * @returns {boolean} True if every column has a column_group.
   */
  hasSuperHeaders() {
    return this.columns.every((col) => col.column_group);
  }

  /**
   * Checks if any columns have allow_filter set to true, indicating that a filter row should be created for the table.
   * @returns {boolean} True if at least one column allows filtering.
   */
  _hasFilters() {
    return this.columns.some((col) => col.allow_filter);
  }
  
  /**
   * Uses column_group property of column specifications to create and append a super-header row to the table,
   * grouping columns under shared headers as specified. 
   * @Example 
   * If columns 0-4 have column_group 'Classification' and columns 5-7 have column_group 'State',
   * a super-header row is created with 'Classification' spanning columns 0-4 and 'State' spanning columns 5-7.
   * @param {HTMLElement} superHeaderRow - The <tr> element representing the super-header row to which the grouped headers will be appended.
  **/
  populateSuperHeaders(superHeaderRow) {
    //Add super-header row if all columns have a column groups defined in specifications, otherwise remove super-header row (which would just be empty)
    if (!this.hasSuperHeaders()) {
      console.log(
        "Column groups incomplete or absent in specifications, skipping super-header creation.",
      );
      return;
    }

    const superHeaderStructure = this._getSuperHeaderStructure(
      this.columns,
    );

    superHeaderStructure.forEach(({ name, colspan }) => {
      let th = document.createElement("th");
      let span = document.createElement("span");
      span.textContent = name;
      th.colSpan = colspan;
      th.classList.add("super_header_cell");
      
      let superHeaderElements = [span]
      // If there are any registered injectors for this super-header name, apply them to the cell's innerHTML
      if(this.superHeaderInjectors.getInjectors(name).length > 0){
        this.superHeaderInjectors.getInjectors(name).forEach((injectorFunction) => {
          superHeaderElements = injectorFunction(superHeaderElements);
        });
      }
      
      th.append(...superHeaderElements);      
      superHeaderRow.append(th);
    });
  }

  /**
   * Creates a super-header row element with the specified ID and returns it.
   * @param {string} superHeaderRowId - The ID for the super-header row.
   * @returns {HTMLElement} The created super-header <tr> element.
   */
  _createSuperHeaderRow(superHeaderRowId) {
    const superHeaderRow = document.createElement("tr");
    superHeaderRow.id = superHeaderRowId;
    return superHeaderRow;
  }

  /**
   * Computes the required colspan values for super-headers based on the column_group properties of the column specifications.
   * Colspans count every column, hidden ones included: DataTables lays the header out over all columns and shrinks the
   * colspans (or removes the cell of an entirely hidden group) to match the visible columns itself.
   * @param {Array} columnsSpecifications
   * @returns - An array of { name, colspan } objects in col_idx order, e.g. [{ name: 'Classification', colspan: 5 }, { name: 'State', colspan: 3 }, ...]
   */
  _getSuperHeaderStructure(columnsSpecifications) {
    try {
      this.validateColumnSpecifications();
    } catch (error) {
      console.error(
        "Error in column specification when getting super header structure:",
        error.message,
      );
      return [];
    }

    const groups = [];

    for (const col of columnsSpecifications) {
      const last = groups[groups.length - 1];
      if (last && last.name === col.column_group) {
        last.colspan++;
      } else {
        groups.push({ name: col.column_group, colspan: 1 });
      }
    }

    return groups;
  }

  //-------------------/
  //  Primary headers  /
  //-------------------/

  /**
   * Populates the primary header row with column title cells.
   * @param {HTMLElement} primaryHeaderRow - The <tr> element representing the primary header row.
   */
  populateColumnTitleHeaders(primaryHeaderRow) {
    this.columns.forEach((col) => {
      // add header
      const th = document.createElement("th");

      if (col.data_type === "checkbox") {
        const masterCheckbox = new MasterCheckbox(col, this);
        th.appendChild(masterCheckbox.createHtmlElement());
        this.state.masterCheckbox = masterCheckbox; // Store reference to the master checkbox for later use
      } 
      else if (col.primaryHeaderInjectors && col.primaryHeaderInjectors.length > 0) {
        let headerElements = [document.createTextNode(col.title)];
        col.primaryHeaderInjectors.forEach((injectorName) => {
          const injectorFunction = this.primaryHeaderInjectors.getInjector(injectorName);
          if (injectorFunction) {
            headerElements = injectorFunction(headerElements);
          }
        });
        th.append(...headerElements);
      }
      else {
        th.textContent = col.title;
      }
      
      if (col.cssClassHeaderCell) {
        th.classList.add(col.cssClassHeaderCell);
      } else {
        th.classList.add("primary_header_cell");
      }

      this._registerGroupBoundaryCell(th, col);

      primaryHeaderRow.append(th);
    });
  }


  //--------------/
  //  Filter row  /
  //--------------/

  /**
   * Creates a filter header row element with the specified ID and returns it.
   * @param {string} filterHeaderRowId - The ID for the filter header row.
   * @returns {HTMLElement} The created filter header <tr> element.
   */
  _createFilterHeaderRow(filterHeaderRowId) {
    const filterHeaderRow = document.createElement("tr");
    filterHeaderRow.id = filterHeaderRowId;
    return filterHeaderRow;
  }

  /**
   * Populates the filter header row with filter interface elements for each column that allows filtering.
   * Hidden columns get a cell (and filter interface) too; DataTables shows it when the column is shown.
   * Any filter header injectors registered for a column's json_id are applied to the filter interface before it is added to the cell.
   * @param {HTMLElement} filterHeaderRow - The <tr> element representing the filter header row.
   */
  populateFilterHeaders(filterHeaderRow) {
    this.columns.forEach((col) => {
      const filterTh = document.createElement("th");

      if (col.cssClassFilterCell) {
        filterTh.classList.add(col.cssClassFilterCell);
      } else {
        filterTh.classList.add("filter_header_cell");
      }

      this._registerGroupBoundaryCell(filterTh, col);

      if (col.allow_filter) {
        let filterInterface = col.type.createFilterInterface(this);

        //Fetch any registered injectors for this column's json_id and apply them to the filter interface
        if(col.filterHeaderInjector) {
          const injectorNames = Array.isArray(col.filterHeaderInjector)
            ? col.filterHeaderInjector
            : [col.filterHeaderInjector];

          for (const injectorName of injectorNames) {
            if (!injectorName) continue;
            let filterInjectorFunction = this.filterHeaderInjectors.getInjector(injectorName);
            if (filterInjectorFunction) {
              filterInterface = filterInjectorFunction(!Array.isArray(filterInterface) ? [filterInterface] : filterInterface);
            }
          }
        }

        if (filterInterface) {
          //Add filter <input> elements  to filter header cell
          if (!Array.isArray(filterInterface)) {
            filterTh.appendChild(filterInterface);
          } else {
            filterInterface.forEach((el) => filterTh.appendChild(el));
          }
        }
      }
      filterHeaderRow.append(filterTh);
    });
  }

  //----------------------/
  //  Category count row  /
  //----------------------/

  /**
   * Creates a category count header row element with the specified ID and returns it.
   * @param {string} categoryCountHeaderRowId - The ID for the category count header row.
   * @returns {HTMLElement} The created category count header row element.
   */
  _createCategoryCountHeaderRow(categoryCountHeaderRowId) {
    const categoryCountHeaderRow = document.createElement("tr");
    categoryCountHeaderRow.id = categoryCountHeaderRowId;
    return categoryCountHeaderRow;
  }
  
  /**
   * Populates the category count header row with category count cells, one per column (hidden columns included).
   * @param {HTMLElement} categoryCountHeaderRow - The <tr> element representing the category count header row.
   */
  createCategoryCountHeaderCells(categoryCountHeaderRow) {
    this.columns.forEach((col) => {
      const categoryCountTh = document.createElement("th");
      categoryCountTh.id = "th_categoryCount_" + col.json_id;

      if (col.cssClassHeaderCell) {
        categoryCountTh.classList.add(col.cssClassHeaderCell);
      } else {
        categoryCountTh.classList.add("primary_header_cell");
      }

      this._registerGroupBoundaryCell(categoryCountTh, col);

      // The count is written to its own element: DataTables wraps the cell's contents in its own markup, which
      // setting the cell's text would remove
      const countLabel = document.createElement("span");
      categoryCountTh.append(countLabel);

      categoryCountHeaderRow.append(categoryCountTh);

      // Register the label so that _updateCategoryCountCells can update every count in one pass
      this.categoryCountCells.push({ col: col, label: countLabel });
    });
  }

  /**
   * Writes the "filtered/base" count of distinct values into each registered category count label.
   * Columns without a base count are left unchanged; a failure for one column does not stop the others.
   * @param {Object} counts - The distinct value counts, with 'base' and 'filtered' objects keyed by column json_id.
   */
  _updateCategoryCountCells(counts) {
    for (const { col, label } of this.categoryCountCells) {
      try
      {
        if(counts['base'][col.json_id])
        {
          let baseCount = counts['base'][col.json_id]
          let filterCount = counts['filtered'][col.json_id] || 0; // Default to 0 if undefined (i.e., no rows match the filter)

          label.textContent = filterCount + "/" + baseCount;
        }
      } catch {
        console.error("Updating unique value counts failed for column:" + col.json_id)
      }
    }
  }

  //------------------------------------/
  //  Column specification validation   /
  //------------------------------------/

  /**
   * Validates the column specifications: col_idx values must be continuous and sorted, and column groups must be
   * either on all or none of the columns and form contiguous blocks.
   * @throws {Error} If any of the checks fails.
   */
  validateColumnSpecifications() {
    if (!this._checkColumnsIdxContinuous(this.columns)) {
      throw new Error(
        "Column specifications must have continuous col_idx values starting from 0 with no gaps",
      );
    }

    if (!this._checkColumnsIdxSorted(this.columns)) {
      throw new Error(
        "Column specifications must be sorted in ascending order of col_idx",
      );
    }

    if (!this._checkAllOrNoneColumnGroups(this.columns)) {
      throw new Error(
        "Column specifications must have either all or none of the columns in a column group",
      );
    }

    if (!this._checkConsecutiveColumnGroups(this.columns)) {
      throw new Error(
        "Column specifications must have column groups that form contiguous blocks of columns",
      );
    }
  }

  /**
   * Assigns each column a col_idx matching its position in the columns array.
   */
  _createColumnIndexes() {
    this.columns.forEach((col, index) => col.col_idx = index);
  }

  /**
   * Checks if none of the columns have a col_idx property.
   * @returns {boolean} True if no column has a col_idx.
   */
  _columnIndexesAbsent() {
    return this.columns.every((col) => !col.hasOwnProperty("col_idx"));
  }

  /**
   * Checks that either all or none of the columns have a column_group, so that grouped and ungrouped columns are not mixed.
   * @param {Array} columnsSpecifications - The columns to check.
   * @returns {boolean} True if all or none of the columns have a column_group.
   */
  _checkAllOrNoneColumnGroups(columnsSpecifications) {
    // Check that all columns have a group or all lack one (don't mix)
    const hasGrouped = columnsSpecifications.some((col) => col.column_group);
    const hasUngrouped = columnsSpecifications.some((col) => !col.column_group);
    return !(hasGrouped && hasUngrouped)
  }

  /**
   * Checks if the col_idx values of the column specifications are continuous, meaning that they form a sequence without any gaps.
   * @param {Array} columnsSpecifications - The columns to check.
   * @returns {boolean} True if each col_idx is exactly one more than the previous one.
   * @throws {Error} If only some of the columns have a col_idx.
   */
  _checkColumnsIdxContinuous(columnsSpecifications) {
    let someColumnsMissingColIdx = columnsSpecifications.some((col) => !col.hasOwnProperty("col_idx"));

    if (someColumnsMissingColIdx) {      
        throw new Error("Either all or none of the column specifications should have a col_idx property");
    }    

    for (let i = 1; i < columnsSpecifications.length; i++) {
      if (
        columnsSpecifications[i].col_idx - columnsSpecifications[i - 1].col_idx !== 1
      ) {
        return false;
      }
    }
    return true;
  }

  /**
   * Checks if the col_idx values of the column specifications are sorted in ascending order.
   * @param {Array} columnsSpecifications - The columns to check.
   * @returns {boolean} True if the col_idx values never decrease.
   */
  _checkColumnsIdxSorted(columnsSpecifications) {
    for (let i = 1; i < columnsSpecifications.length; i++) {
      if (
        columnsSpecifications[i].col_idx < columnsSpecifications[i - 1].col_idx
      ) {
        return false;
      }
    }
    return true;
  }

  /**
   * Checks if the column groups are consecutive, meaning that they form contiguous blocks of columns.
   * @param {Array} columnSpecification - An array of column specification objects defining the properties and behaviors of each column in the data table.
   * @returns Boolean indicating whether the column groups are consecutive/contiguous
  */
  _checkConsecutiveColumnGroups(columnsSpecifications) {
    if (!columnsSpecifications.some((col) => !col.column_group)) {
      return true; // If no columns have a column_group, we consider them as consecutive by default
    }

    const sorted = [...columnsSpecifications].sort(
      (a, b) => a.col_idx - b.col_idx,
    );
    const closedGroups = new Set();
    let currentGroup = null;

    for (const col of sorted) {
      if (col.column_group !== currentGroup) {
        // true = end of group
        if (closedGroups.has(col.column_group)) {
          //group previously closed
          throw new Error(
            `column_group "${col.column_group}" is non-contiguous: it appears at col_idx ${col.col_idx} after being interrupted by other groups`,
          );
        }
        if (currentGroup !== null) closedGroups.add(currentGroup);
        currentGroup = col.column_group;
      }
    }
    return true;
  }

  //--------------------------------/
  //  Data Table Column Definitions /
  //--------------------------------/

  /**
    * Converts a column specification into a DataTables column definition object.
    * @param {Column} column - The Column instance representing the column specification.
    * @returns {Object} - The DataTables column definition object with the appropriate data and render properties.
  */
  columnToDataTableColDef(column) {
    const colDef = { data: column.json_id };
    // DataTables writes the title into the title row cell as HTML, so it is escaped. Without a title DataTables takes
    // it from the first single-column header cell from the top, which can be a one-column super-header group.
    // The checkbox column has none, as writing one would replace the master checkbox. Columns with primary header
    // injectors have none either, as it would replace the injected header content (their cell already holds the title).
    const hasPrimaryHeaderInjectors = column.primaryHeaderInjectors && column.primaryHeaderInjectors.length > 0;
    if (column.data_type !== "checkbox" && !hasPrimaryHeaderInjectors) {
      colDef.title = $.fn.dataTable.util.escapeHtml(String(column.title ?? ""));
    }
    colDef.render = (data, type, row, meta) => column.type.dataTableRenderer(data, type, row, meta, this);
    colDef.createdCell = (cell, cellData, rowData, rowIndex, colIndex) => column.type.postCreationTasks(cell, cellData, rowData, rowIndex, colIndex, this);
    colDef.visible = column.visible !== false; // Default to true if not specified
    colDef.orderable = column.orderable !== false; // Default to true if not specified
    colDef.name = column.json_id; // Set the name property to the json_id for easier reference
    colDef.width = column.width;
    return colDef;
  }


  //-------------------------/
  //  Configuration request  /
  //-------------------------/

  /**
   * Fetches the configuration for a data table and its columns.
   * @param {string} dataTableConfigName - The name of the data table configuration.
   * @param {string} dataTableConfigVariant - The variant of the data table configuration.
   * @param {string} columnConfigName - The name of the column configuration.
   * @param {string} columnConfigVariant - The variant of the column configuration.
   * @returns {Promise<Object>} - A promise resolving to the fetched configuration objects.
   */
  static async fetchConfiguration(dataTableConfigName, dataTableConfigVariant, columnConfigName, columnConfigVariant,) {
    
     const [cols, datatable] = await Promise.all([
      TableManager._fetchConfigurationAsync(
        "column",
        columnConfigName,
        columnConfigVariant),      
      TableManager._fetchConfigurationAsync(
        "datatable",
        dataTableConfigName,
        dataTableConfigVariant,
      )]);      

      return {
        columnsSpecifications: cols,
        datatableConfiguration: datatable,
      };

  }

  /**
   * Fetches a configuration asynchronously from the API endpoint. Endpoint format: /table_provider/configuration/{configurationType}/{tableName}/{configurationVariant}
   * @param {string} configurationType - The type of the configuration.
   * @param {string} tableName - The name of the table.
   * @param {string} configurationVariant - The variant of the configuration.
   * @returns {Promise<Object>} - A promise resolving to the fetched configuration object.
   */
  static async _fetchConfigurationAsync(
    configurationType,
    tableName,
    configurationVariant,
  ) {
    if (!configurationType || !tableName || !configurationVariant) {
      throw new Error(
        "configurationType, tableName and configurationVariant are required",
      );
    }

    const url = `/table_provider/configuration/${encodeURIComponent(
      configurationType,
    )}/${encodeURIComponent(tableName)}/${encodeURIComponent(
      configurationVariant,
    )}`;

    try {
      const resp = await fetch(url, {
        method: "GET",
        headers: { Accept: "application/json" },
        credentials: "same-origin",
      });

      if (!resp.ok) {
        const text = await resp.text();
        throw new Error(
          `Failed to fetch configuration: ${resp.status} ${resp.statusText} - ${text}`,
        );
      }

      const data = await resp.json();
      return data;
    } catch (err) {
      console.error("Error fetching table configuration:", err);
      throw err;
    }
  }

  static showLoadingIndicator(loadingDivId, tableDivId) {

    let loadingDivParent = document.getElementById(loadingDivId)
    loadingDivParent.classList.add("tm_loading_notice_parent");
    loadingDivParent.classList.add("tm_visible_container");
    
    let loadingDiv = document.createElement("div")
    loadingDiv.classList.add("tm_loading_notice_container");

    let loadingText = document.createElement("span");
    loadingText.textContent = "Loading..."; 
    let loadingSpinner = document.createElement("img");
    loadingSpinner.src = "/static/home/images/gpcr_loading.gif";
    
    loadingDiv.appendChild(loadingText);
    loadingDiv.appendChild(loadingSpinner);
    loadingDivParent.appendChild(loadingDiv);

    document.getElementById(tableDivId).classList.add("tm_hidden_container");
  }

  /**
   * Replaces the loading spinner with an error message and leaves the table hidden. Use when the table
   * configuration or data could not be loaded, so the page does not show "Loading..." forever.
   * @param {string} loadingDivId - Id of the element holding the loading indicator.
   * @param {string} [message] - Message to show to the user.
   */
  static showLoadingError(loadingDivId, message = "Failed to load the table. Please try refreshing the page.") {
    const loadingDivParent = document.getElementById(loadingDivId);
    loadingDivParent.classList.add("tm_loading_notice_parent");
    loadingDivParent.classList.add("tm_visible_container");
    loadingDivParent.classList.remove("tm_hidden_container");

    const errorDiv = document.createElement("div");
    errorDiv.classList.add("tm_loading_notice_container");
    const errorText = document.createElement("span");
    errorText.textContent = message;
    errorDiv.appendChild(errorText);
    loadingDivParent.replaceChildren(errorDiv);
  }

  static hideLoadingIndicator(loadingDivId, tableDivId) {
    document.getElementById(tableDivId).classList.remove("tm_hidden_container");
    document.getElementById(tableDivId).classList.add("tm_visible_container");
    document.getElementById(loadingDivId).classList.remove("tm_visible_container");
    document.getElementById(loadingDivId).classList.add("tm_hidden_container");
  }
}

//----------------------//
//                      //
// Table Event Register //
//                      //
//----------------------//

class TableEventRegister {
  /**
   * Constructs an empty registry of named event handlers.
   */
  constructor() {
    this.eventHandlers = {};
  }

  /**
   * Registers an event handler under a name, replacing any handler already registered with that name.
   * @param {string} eventHandlerName - The name to register the handler under.
   * @param {Function} eventHandlerFunction - The event handler function.
   */
  registerEventHandler(eventHandlerName, eventHandlerFunction) {
    this.eventHandlers[eventHandlerName] = eventHandlerFunction;
  }

  /**
   * Gets the event handler registered under a name.
   * @param {string} eventHandlerName - The name the handler was registered under.
   * @returns {Function|undefined} The event handler function, or undefined if none is registered.
   */
  getEventHandler(eventHandlerName) {
    return this.eventHandlers[eventHandlerName];
  }
}

//------------------------//
//                        //
// Cell Injector Register //
//                        //
//------------------------//

class CellInjectorRegister {
  /**
   * Constructs an empty registry of named injector functions.
   */
  constructor() {
    this.injectors = {};
  }

  /**
   * Registers an injector function under a name, replacing any injector already registered with that name.
   * @param {string} injectorName - The name to register the injector under.
   * @param {Function} injectorFunction - The injector function.
   */
  registerInjector(injectorName, injectorFunction) {
    this.injectors[injectorName] = injectorFunction;
  }

  /**
   * Gets the injector registered under a name.
   * @param {string} injectorName - The name the injector was registered under.
   * @returns {Function|undefined} The injector function, or undefined if none is registered.
   */
  getInjector(injectorName) {
    return this.injectors[injectorName];
  }
}

//-------------------------------//
//                               //
// SuperHeader Injector Register //
//                               //
//-------------------------------//

class SuperHeaderInjectorRegister {
  /**
   * Constructs an empty registry of super-header injector functions.
   */
  constructor() {
    this.injectors = {};
  }

  /**
   * Registers an injector function for a super-header. Several injectors can be registered for the same super-header;
   * they are applied in registration order.
   * @param {string} superHeaderName - The name of the super-header (its column group).
   * @param {Function} injectorFunction - The injector function.
   */
  registerInjector(superHeaderName, injectorFunction) {
    if (this.injectors[superHeaderName] == undefined) {
      this.injectors[superHeaderName] = []
    }
    this.injectors[superHeaderName].push(injectorFunction);
  }

  /**
   * Gets the injectors registered for a super-header.
   * @param {string} superHeaderName - The name of the super-header (its column group).
   * @returns {Function[]} The injector functions in registration order; empty if none are registered.
   */
  getInjectors(superHeaderName) {
    return this.injectors[superHeaderName] || [];
  }
}

//----------------------//
//                      //
// Event Pub/Sub System //
//                      //
//----------------------//

class EventPubSub{
    /**
     * Constructs an event publisher with no subscribers.
     */
    constructor(){
        this.events = {}
    }

    /**
     * Subscribes a handler function to an event.
     * @param {string} event - The name of the event.
     * @param {Function} handler - The function called with the event data when the event is published.
     * @returns {Function} A function that unsubscribes the handler, so callers don't need to keep the handler reference.
     */
    subscribe(event, handler){
        if(!this.events[event]){
            this.events[event] = []
        }
        this.events[event].push(handler)
        // Return an unsubscribe function so callers don't need to remember the handler reference
        return () => this.unsubscribe(event, handler);
    }

    /**
     * Unsubscribes a handler function from an event. Does nothing if the handler is not subscribed.
     * @param {string} event - The name of the event.
     * @param {Function} handler - The handler function to remove.
     */
    unsubscribe(event, handler){
        if(this.events[event]){
            const index = this.events[event].findIndex(item => item === handler)
            // Guard against index being -1 (handler not found). splice(-1, 1) would remove the last element.
            if(index !== -1){
                this.events[event].splice(index, 1);
            }
        }
    }

    /**
     * Publishes an event, calling every subscribed handler with the data. Errors in one handler don't prevent other
     * handlers from running.
     * @param {string} event - The name of the event.
     * @param {*} [data] - Optional data passed to each handler.
     */
    publish(event, data){
        if(this.events[event]){
            this.events[event].forEach(handler => {
                try {
                    handler(data);
                } catch(error) {
                    console.error(`Error in event handler for '${event}':`, error);
                }
            });
        }
    }
}

//---------------//
//               //
//  Fetch Cache  //
//               //
//---------------//

class FetchCache {
  /**
   * Constructs an empty cache.
   * @param {number} [maxEntries=200] - The maximum number of entries kept; the oldest entry is evicted beyond this.
   */
  constructor(maxEntries = 200) {
    this.cache = new Map();
    this.maxEntries = maxEntries;
  }

  /**
   * Gets the cached value for a key object.
   * @param {Object} keyObject - The key object; property order does not matter.
   * @returns {*} The cached value, or undefined if there is none.
   */
  get(keyObject) {
    return this.cache.get(this.createKey(keyObject));
  }

  /**
   * Caches a value for a key object, making it the most recent entry and evicting the oldest entry if the cache is full.
   * @param {Object} keyObject - The key object; property order does not matter.
   * @param {*} value - The value to cache.
   */
  push(keyObject, value) {
    const key = this.createKey(keyObject);
    this.cache.delete(key); // re-insert so the entry becomes the most recent
    this.cache.set(key, value);
    if (this.cache.size > this.maxEntries) {
      this.cache.delete(this.cache.keys().next().value); // evict the oldest entry
    }
  }

  /**
   * Creates the cache key for an object. The canonical JSON string (with sorted keys) is used directly as the key.
   * @param {Object} object - The key object.
   * @returns {string} The canonical JSON string of the object.
   */
  createKey(object) {
    return JSON.stringify(this.sortKeys(object));
  }

  /**
   * Recursively sorts the keys of objects (including those nested in arrays) so equal objects serialise identically.
   * @param {*} obj - The value to canonicalise.
   * @returns {*} A copy of the value with all object keys in sorted order.
   */
  sortKeys(obj) {
  if (Array.isArray(obj)) return obj.map(item => this.sortKeys(item));
  if (obj !== null && typeof obj === 'object') {
    return Object.keys(obj)
      .sort()
      .reduce((result, key) => {
        result[key] = this.sortKeys(obj[key]);
        return result;
      }, {});
  }
  return obj;
}

  /**
   * Removes all entries from the cache.
   */
  clear() {
    this.cache.clear();
  }
}

export { TableManager };


