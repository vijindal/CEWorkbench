package org.ce;

import org.ce.ExpMcsContext;
import org.ce.ui.gui.MainWindow;
import javax.swing.*;

/**
 * GUI entry point for the CE Thermodynamics Workbench.
 *
 * <p>Builds the application infrastructure (workspace, stores, workflows, service)
 * and launches the Swing main window on the Event Dispatch Thread.</p>
 *
 * <p>For the CLI pipeline demo see {@link org.ce.ui.cli.Main}.</p>
 */
public class ExpMcs {

    public static void main(String[] args) {

        // Infrastructure
        ExpMcsContext appCtx = new ExpMcsContext();

        // Launch GUI on EDT
        SwingUtilities.invokeLater(() -> {
            try {
                UIManager.setLookAndFeel(UIManager.getSystemLookAndFeelClassName());
            } catch (Exception ignored) {}

            MainWindow window = new MainWindow(appCtx);
            window.setVisible(true);
        });
    }
}
